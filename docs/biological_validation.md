# 真实标签下的可靠性验证

在本次选择的 3 个公开数据集、3 个固定随机种子上，优化版保留了原版的观测分数、自动阈值分类和固定阈值分类，未观察到加速带来的准确性下降。原版算法的检测能力和自动阈值仍有明显局限，尤其不能把数值一致性当作对所有样本检测效果的保证。

## 数据与固定协议

数据来自 Xi 与 Li 的公开 [Doublet-Detection-Benchmark](https://github.com/xnnba1984/Doublet-Detection-Benchmark)，固定为 [Zenodo 4062232 v1](https://zenodo.org/records/4062232)，按 CC-BY-4.0 署名使用。原始研究为 [Xi & Li, Cell Systems, 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7897250/)。选择覆盖两种实验标注技术，同时保留了较难的小数据集，没有按测试结果筛选数据集。

| 数据集 | 细胞 × 基因 | 实验双细胞数 | 标签来源 |
| --- | --- | --- | --- |
| J293t-dm | 500 × 16374 | 42（8.40%） | Jurkat／HEK293T 混合，demuxlet |
| pbmc-1A-dm | 3298 × 15170 | 120（3.64%） | PBMC，demuxlet |
| pbmc-ch | 15272 × 21639 | 2545（16.66%） | PBMC，Cell Hashing |

共 19070 个细胞、2707 个实验标签双细胞。RDS 文件的 CRC、SHA256、预处理矩阵与标签校验值保存在 [数据注册表](../validation/datasets.json) 及结果中。RDS 的基因 × 细胞 CSC 缓冲区直接转成细胞 × 基因 CSR，标签沿原列序保留；命名标签存在时检查与列名一致。检查原始非负整数计数、非空细胞、唯一细胞标识及维数，不额外筛选细胞，不拼接样本。

首次运行前固定 [protocol.json](../validation/protocol.json)：随机种子 0、1、2；默认预期双细胞率 0.1、模拟比例 2、30 个主成分、ARPACK、85 分位基因筛选、最小 counts/cells 均为 3；无 log 变换，保留中心化和方差缩放。没有用真实标签估计预期双细胞率或选择参数。模型完成评分后才读取标签。主指标为 AUROC 和 AP；AP 使用 sklearn 的 average_precision_score，非梯形 PR 积分。分类同时报告原有自动阈值和预先固定的 0.15 阈值。

比较原始提交 `67f8ecb`、上一提交 `720da35`、当前串行版、当前 8 线程／低内存 PCA 版；另对不超过 5000 个细胞的数据运行 sklearn 精确近邻作为独立搜索对照。每次完整流程使用新子进程，BLAS 限制单线程，交替配置顺序；计时和 Linux VmHWM 峰值在评分结束时读取，排除后续标签指标、计数校验和近邻审计。

## 准确性与重构一致性

下表为 3 个种子的均值 ± 种子间标准差；原版与优化版数值相同。

| 数据集 | AUROC（原版／优化版） | AP（原版／优化版） | AP 的常数分数基线 |
| --- | --- | --- | --- |
| J293t-dm | 0.5762 ± 0.0085 | 0.2462 ± 0.0079 | 0.0840 |
| pbmc-1A-dm | 0.7349 ± 0.0053 | 0.2513 ± 0.0068 | 0.0364 |
| pbmc-ch | 0.7774 ± 0.0008 | 0.5172 ± 0.0021 | 0.1666 |

相对原版和上一提交，9 个数据集／种子组合的优化版观测分数最大绝对差为 0，自动分类与固定阈值分类一致率均为 100%；选中基因、模拟父细胞及模拟计数的规范化 SHA256 均一致。双细胞评分本身没有使用实验标签。

预设的工程回归界限为 AUROC 不下降超过 0.005、AP 不下降超过 0.01、可评估的自动分类一致率至少 99%；优化版相对上一提交 9/9 通过。使用 200 次配对、按标签分层的细胞 bootstrap 估计变化区间，观测分数相同的组合其 ΔAUROC／ΔAP 区间为 [0, 0]。这表明这些输入上的实现等价，不是对新组织、供者或实验批次的置信区间；3 个种子也不是 3 个独立生物重复。

![预先固定 seed 0 的 ROC、PR 和自动阈值点](biological_validation.png)

图中原版与优化曲线重合，橙色三角为优化版自动阈值操作点；灰色虚线为 ROC 随机线或 PR 阳性率基线。图使用固定 seed 0，表格与完整结果包含全部 3 个种子。

## 自动阈值的实际局限

| 数据集 | 3 个种子的自动分类数 | 对实验阳性标签的召回率范围 |
| --- | --- | --- |
| J293t-dm | 7、6、5 | 11.90%–14.29% |
| pbmc-1A-dm | 10、9、10 | 5.00%–5.83% |
| pbmc-ch | 3、1517、1322 | 0.12%–37.80% |

pbmc-ch 的自动阈值依次为 0.8221、0.2306、0.2424；seed 0 仅检出 2545 个实验阳性中的 3 个。原版、上一提交和优化版均出现这一现象，所以它不是此次加速引入的回归，但说明直接依赖自动阈值可能严重漏检。没有事后按标签修改阈值或挑选随机种子来掩盖这一结果。

实验标签也不是完整无误的全部双细胞真值。demuxlet 与 Cell Hashing 依赖供者／标签差异，可能漏掉同供者或同标签双细胞，也可能标注表达相似、难以从 RNA 区分的双细胞；原始基准论文明确讨论了这些限制。因此这里的召回率和精确率针对所发布的实验标签，不能直接解释为所有真实双细胞的检测率。J293t-dm 的总体排序表现有限，其原因没有在本次验证中进一步定位。

## 近邻召回与可选后端

每个数据集／种子固定抽取 512 个观测与模拟混合点，以全体流形上的 sklearn 暴力精确近邻为参照。严格按索引集合计算 Recall@k；距离并列时，不同但等距的邻居也可能降低这一严格指标。

| 数据集 | 默认 Annoy 10 树平均 Recall@k | 固定 50 树平均 Recall@k |
| --- | --- | --- |
| J293t-dm | 88.72% | 98.32% |
| pbmc-1A-dm | 82.90% | 97.73% |
| pbmc-ch | 81.58% | 97.89% |

并行化没有修改默认的树数、搜索预算或索引。提高树数会同时增加索引构建成本和默认搜索预算；以上高召回设置只是预先指定的近邻审计，不是按标签调参。

完整精确近邻对照中，J293t-dm 的平均 AUROC／AP 为 0.5857／0.2485；pbmc-1A-dm 为 0.7320／0.2445。后者 AP 低于默认近似近邻的 0.2513，其中一个种子的下降超过预设 0.01 工程界限。精确几何邻居不会自动带来更好的实验标签检测，因此保留原默认搜索方式，精确后端仍由 `use_approx_neighbors=False` 显式选择。pbmc-ch 没有执行全体精确分类，仅做 512 点精确近邻审计。

## 性能与交付

| 数据集 | 原始提交耗时 | 优化组合耗时 | 原始／优化峰值 RSS |
| --- | --- | --- | --- |
| J293t-dm | 0.222 s | 0.189 s | 267.8／251.4 MiB |
| pbmc-1A-dm | 1.457 s | 0.484 s | 426.4／290.3 MiB |
| pbmc-ch | 8.912 s | 1.504 s | 862.9／493.1 MiB |

时间与内存均为三个独立进程的中位数，优化组合显式使用 `n_jobs=8, memory_efficient=True`。小数据集相对上一提交串行默认值没有加速，线程和稀疏求解的开销会抵消收益。真实数据的性能结果是本机观测，不是跨机器承诺。

新增模拟内核对规范 CSR 行做两次合并：先统计每列输出非零数，再直接写入最终 CSC，不分配 E1、E2 或额外 CSR 输出。int32/int64/float32/float64 保持值类型，其他类型走 SciPy。固定种子的 UMI 下采样仍保留旧 CSC 抽样／相加路径，因为旧版未排序的稀疏存储顺序影响二项抽样序列。

隔离模拟基准（5 万细胞 × 2000 基因、初始密度 5%、3 次中位数）中，旧路径峰值为 594.4 MiB，新路径为 441.6 MiB，降低约 25.7%；耗时为 0.307 s／0.314 s。该内核主要改善内存，当前没有观测到内核速度提升。输出规范化校验值完全一致，详见 [模拟基准记录](simulation_benchmark_results.json)。

本地生成 Linux x86_64／CPython 3.12 wheel，经 auditwheel 检查与修复并实际安装测试。跨平台 wheel 工作流覆盖 Linux、Windows、macOS Intel／ARM 和 CPython 3.10–3.13，产物保存为 CI artifacts；远端构建尚未执行，没有发布到 PyPI。

## 复现

```bash
python -m pip install '.[test]'
# 数据转换还需要 Rscript 和 Matrix；分析本身由 Python/C 运行。
python -m validation.prepare_data --cache-dir validation_data
mkdir -p validation_results/original validation_results/previous
git archive 67f8ecb src | tar -x -C validation_results/original
git archive 720da35 src | tar -x -C validation_results/previous
python -c "import importlib, shutil; shutil.copy2(importlib.import_module('scrublet._native').__file__, 'validation_results/previous/src/scrublet/')"
python -m validation.run_biology --data-dir validation_data \
  --output-dir validation_results/bio \
  --original-source validation_results/original/src/scrublet \
  --previous-source validation_results/previous/src/scrublet
python -m validation.plot_biology --results-dir validation_results/bio \
  --output validation_results/biology.png
python -m benchmarks.benchmark_simulation
```

基线源码目录必须来自指定提交；上一提交可复用相同版本的已编译 `_native` 扩展，其已有三个数值接口保持不变。结果会记录实际后端。原始文件只下载所需 ZIP 成员并检查 CRC/SHA256，也可通过 `--archive` 提供经 Zenodo MD5 验证的完整 ZIP。大数据和逐细胞结果保存在被 Git 忽略的目录。

本地检查结果：C 后端源码和修复后 wheel 均通过 249 项测试；不含 C 扩展的回退 wheel 通过 141 项、跳过 108 项原生相关测试。验证工具的指标、配对 bootstrap、近邻集合计算和范围下载校验也有独立单元测试。

完整固定协议、数据校验、逐种子指标、混淆矩阵、bootstrap 区间、近邻审计和运行环境见 [biological_validation_results.json](biological_validation_results.json)。当前结论覆盖这三组处理后的公开数据；未验证所有组织／平台、同型双细胞的完整真值、下游差异表达或轨迹分析。自动阈值稳定性应作为后续单独改进和留出数据验证的重点。
