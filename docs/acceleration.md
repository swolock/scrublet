# C 加速实现与验证

本次重构保留 `Scrublet` 和已有辅助函数的 Python 调用方式，通过可选的 NumPy C 扩展加速数值内核。选择 C 是为了直接接入现有 NumPy／SciPy 数据结构，沿用 setuptools 构建，不再引入 Rust 工具链或额外运行时。

## 实现范围

| 步骤 | 原实现 | 新实现 |
| --- | --- | --- |
| 稀疏均值／方差 | 计算均值、复制并平方整个稀疏矩阵、再次求均值 | 在 CSC／CSR 压缩段内一次遍历，累计和与平方和 |
| 按行缩放／UMI 归一化 | 创建细胞数 × 细胞数的 LIL 对角矩阵，再做稀疏乘法 | 按 CSC 行索引直接缩放非零元素 |
| 双细胞评分 | 构建邻居标签矩阵、布尔掩码和多个向量中间结果 | 在一个 C 循环中统计模拟邻居并计算贝叶斯分数与标准误 |

`get_vscores` 和 z-score 预处理复用融合的均值／方差计算。三个 C 内核在数值循环期间释放 GIL；没有开启 fast-math，也没有增加 OpenMP 线程。底层入口检查数组维数、压缩指针和索引边界。

随机配对和二项下采样保留原有 NumPy 随机数实现。PCA／SVD、精确近邻和近似近邻继续使用原有依赖；这些步骤本来已有编译实现。默认的中心化 PCA 仍需稠密矩阵，因此本次改动没有消除其内存开销。

方差计算将实数输入提升到 float64，避免原实现对整数原地平方时的溢出。非规范稀疏矩阵先在副本中合并重复索引。float32 输入可能与旧版有浮点舍入差异，临界基因筛选或距离并列时也可能影响后续结果；不承诺所有输入逐位一致。

同时修复了两个在新依赖版本下可触发的问题：长度不同的父细胞列表显式使用一维 object 数组；PCA 输入显式转为 ndarray，支持仅中心化的路径。

## 安装与选择后端

在支持依赖的 Python 环境中运行：

```bash
python -m pip install .
python -c "import scrublet; print(scrublet.get_backend())"
```

成功编译后输出 `c`。需要系统 C 编译器和 Python 开发头文件；隔离构建会安装 NumPy 头文件。编译不可用时，setuptools 的可选扩展机制允许安装 Python 回退版本。请通过 `get_backend()` 确认实际后端，不能只凭安装成功判断 C 扩展是否存在。

显式安装回退版本，或者在运行时关闭 C 后端：

```bash
SCRUBLET_DISABLE_NATIVE=1 python -m pip install .
SCRUBLET_DISABLE_NATIVE=1 python your_analysis.py
```

环境变量需要在导入 `scrublet` 前设置。回退实现仍使用 NumPy／SciPy 的编译运算，并非逐元素执行 Python 循环。

## 测试

```bash
python -m pip install '.[test]'
python -m pytest -q
```

测试覆盖原评分公式、稀疏格式与数值类型、重复索引、整数平方溢出、只读／非连续输入、非法缓冲区、归一化分支和完整流程。完整流程对照包括 PCA／SVD、精确／近似近邻、UMI 下采样、基因筛选、双细胞父细胞、分数、标准误及固定阈值分类。C 扩展缺失时相关测试会跳过，应检查测试报告是否存在跳过项。

本次在 Python 3.12 环境中验证了源码安装、sdist、C wheel 和显式关闭扩展的纯 Python wheel。C 版通过 141 项测试。另以失败的编译器命令验证可选扩展机制，并对生成的回退 wheel 运行测试：63 项通过、78 项因缺少 C 扩展而跳过，包含完整回退流程的运行验证。

## 性能复现

```bash
python benchmarks/benchmark_native.py --cells 10000 --genes 2000 --neighbors 150 --repeats 5
python benchmarks/benchmark_native.py --cells 10000 --genes 2000 --neighbors 150 --repeats 5 --pipeline
```

基准先校验数值，再预热并报告多次测量的中位数。固定随机种子为 42，稀疏矩阵初始密度为 5%，会移除生成的显式零。邻居矩阵为 3 万行 × 150 列。BLAS 限制为一个线程，Annoy 保留原来的构建设置。

内核基准直接对照原实现的运算步骤。`--pipeline` 对照本次重构后的 Python 回退版，采用近似近邻、20 个主成分和 randomized PCA；完整流程的近邻数由 Scrublet 默认值决定，`--neighbors` 只控制内核基准。

如需与原始版本完整流程比较，可将原版本的包源码放到独立目录，然后运行：

```bash
python benchmarks/benchmark_native.py --baseline-source /path/to/original/src/scrublet --repeats 5
```

此选项也会执行完整流程，校验新旧观测细胞分数，并交替运行原版与 C 版以减轻运行顺序造成的偏差。具体机器上的测量结果见同目录的 `benchmark_results.json`。

本机 Linux x86_64、Python 3.12.15、NumPy 2.5.4、SciPy 1.18.1，以上述 1 万细胞 × 2 千基因输入测量 5 次所得中位数：

| 项目 | 原版耗时 | C 版耗时 | 加速倍数 |
| --- | --- | --- | --- |
| 均值／方差内核 | 3.56 ms | 0.55 ms | 6.51× |
| 行归一化内核 | 25.87 ms | 1.36 ms | 19.04× |
| 评分内核 | 9.33 ms | 2.94 ms | 3.17× |
| 完整流程，对照原始提交 `67f8ecb` | 5.21 s | 4.11 s | 1.27× |

相同输入下，C 版相对本次重构的 Python 回退版为 1.04×；回退版也受益于取消 LIL 对角矩阵等结构性优化。这些数字来自不同测量组，存在运行波动。

内核加速倍数不能当作完整流程的加速倍数。PCA、近邻搜索和数据形状都会影响总耗时；合成数据的结果也不代表真实样本的性能或生物学检测准确率。
