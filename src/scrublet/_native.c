/* Small, optional NumPy C extension. No fast-math: preserve the scoring model. */
#define PY_SSIZE_T_CLEAN
#define NPY_NO_DEPRECATED_API NPY_1_7_API_VERSION
#include <Python.h>
#include <numpy/arrayobject.h>
#include <numpy/npy_math.h>
#include <math.h>

static PyArrayObject *array_1d(PyObject *object, int type)
{
    PyArrayObject *array = (PyArrayObject *)PyArray_FROM_OTF(
        object, type, NPY_ARRAY_IN_ARRAY);
    if (array != NULL && PyArray_NDIM(array) != 1) {
        Py_DECREF(array);
        PyErr_SetString(PyExc_ValueError, "expected a one-dimensional array");
        return NULL;
    }
    return array;
}

static PyObject *sparse_moments(PyObject *self, PyObject *args)
{
    PyObject *data_obj, *ptr_obj;
    Py_ssize_t size;
    PyArrayObject *data = NULL, *ptr = NULL, *mean = NULL, *variance = NULL;
    if (!PyArg_ParseTuple(args, "OOn", &data_obj, &ptr_obj, &size))
        return NULL;
    data = array_1d(data_obj, NPY_DOUBLE);
    ptr = array_1d(ptr_obj, NPY_INTP);
    if (data == NULL || ptr == NULL)
        goto fail;
    npy_intp n = PyArray_SIZE(ptr) - 1;
    npy_intp nnz = PyArray_SIZE(data);
    const npy_intp *p = (const npy_intp *)PyArray_DATA(ptr);
    if (n < 0 || size < 0 || p[0] != 0 || p[n] != nnz) {
        PyErr_SetString(PyExc_ValueError, "invalid sparse dimensions or indptr");
        goto fail;
    }
    for (npy_intp j = 0; j < n; ++j) {
        if (p[j] < 0 || p[j] > p[j + 1] || p[j + 1] > nnz) {
            PyErr_SetString(PyExc_ValueError, "invalid sparse indptr");
            goto fail;
        }
    }
    mean = (PyArrayObject *)PyArray_SimpleNew(1, &n, NPY_DOUBLE);
    variance = (PyArrayObject *)PyArray_SimpleNew(1, &n, NPY_DOUBLE);
    if (mean == NULL || variance == NULL)
        goto fail;
    const double *values = (const double *)PyArray_DATA(data);
    double *m = (double *)PyArray_DATA(mean);
    double *v = (double *)PyArray_DATA(variance);
    Py_BEGIN_ALLOW_THREADS
    for (npy_intp j = 0; j < n; ++j) {
        double sum = 0.0, squares = 0.0;
        for (npy_intp i = p[j]; i < p[j + 1]; ++i) {
            double x = values[i];
            sum += x;
            squares += x * x;
        }
        m[j] = size ? sum / (double)size : NPY_NAN;
        v[j] = size ? squares / (double)size - m[j] * m[j] : NPY_NAN;
    }
    Py_END_ALLOW_THREADS
    Py_DECREF(data);
    Py_DECREF(ptr);
    return Py_BuildValue("NN", mean, variance);
fail:
    Py_XDECREF(data);
    Py_XDECREF(ptr);
    Py_XDECREF(mean);
    Py_XDECREF(variance);
    return NULL;
}

static PyObject *scale_rows(PyObject *self, PyObject *args)
{
    PyObject *data_obj, *indices_obj, *factors_obj;
    PyArrayObject *data = NULL, *indices = NULL, *factors = NULL, *result = NULL;
    if (!PyArg_ParseTuple(args, "OOO", &data_obj, &indices_obj, &factors_obj))
        return NULL;
    data = array_1d(data_obj, NPY_DOUBLE);
    indices = array_1d(indices_obj, NPY_INTP);
    factors = array_1d(factors_obj, NPY_DOUBLE);
    if (data == NULL || indices == NULL || factors == NULL)
        goto fail;
    npy_intp n = PyArray_SIZE(data), nrows = PyArray_SIZE(factors);
    if (PyArray_SIZE(indices) != n) {
        PyErr_SetString(PyExc_ValueError, "data and indices lengths differ");
        goto fail;
    }
    result = (PyArrayObject *)PyArray_SimpleNew(1, &n, NPY_DOUBLE);
    if (result == NULL)
        goto fail;
    const double *values = (const double *)PyArray_DATA(data);
    const double *weights = (const double *)PyArray_DATA(factors);
    const npy_intp *rows = (const npy_intp *)PyArray_DATA(indices);
    double *out = (double *)PyArray_DATA(result);
    int invalid = 0;
    Py_BEGIN_ALLOW_THREADS
    for (npy_intp i = 0; i < n; ++i) {
        if (rows[i] < 0 || rows[i] >= nrows) {
            invalid = 1;
            break;
        }
        out[i] = values[i] * weights[rows[i]];
    }
    Py_END_ALLOW_THREADS
    if (invalid) {
        PyErr_SetString(PyExc_ValueError, "row index out of bounds");
        goto fail;
    }
    Py_DECREF(data);
    Py_DECREF(indices);
    Py_DECREF(factors);
    return (PyObject *)result;
fail:
    Py_XDECREF(data);
    Py_XDECREF(indices);
    Py_XDECREF(factors);
    Py_XDECREF(result);
    return NULL;
}

static PyObject *doublet_scores(PyObject *self, PyObject *args)
{
    PyObject *neighbors_obj;
    Py_ssize_t n_obs, n_sim;
    double rho, stdev_rho;
    PyArrayObject *neighbors = NULL, *scores = NULL, *errors = NULL;
    if (!PyArg_ParseTuple(args, "Onndd", &neighbors_obj, &n_obs, &n_sim,
                          &rho, &stdev_rho))
        return NULL;
    if (n_obs <= 0 || n_sim <= 0 || n_sim > PY_SSIZE_T_MAX - n_obs ||
            !isfinite(rho) || rho <= 0.0 || rho >= 1.0 ||
            !isfinite(stdev_rho) || stdev_rho < 0.0) {
        PyErr_SetString(PyExc_ValueError, "invalid cell counts or doublet rate");
        return NULL;
    }
    neighbors = (PyArrayObject *)PyArray_FROM_OTF(
        neighbors_obj, NPY_INTP, NPY_ARRAY_IN_ARRAY);
    if (neighbors == NULL)
        goto fail;
    if (PyArray_NDIM(neighbors) != 2) {
        PyErr_SetString(PyExc_ValueError, "neighbors must be two-dimensional");
        goto fail;
    }
    npy_intp n = PyArray_DIM(neighbors, 0), k = PyArray_DIM(neighbors, 1);
    scores = (PyArrayObject *)PyArray_SimpleNew(1, &n, NPY_DOUBLE);
    errors = (PyArrayObject *)PyArray_SimpleNew(1, &n, NPY_DOUBLE);
    if (scores == NULL || errors == NULL)
        goto fail;
    const npy_intp *indices = (const npy_intp *)PyArray_DATA(neighbors);
    double *s = (double *)PyArray_DATA(scores), *e = (double *)PyArray_DATA(errors);
    double r = (double)n_sim / (double)n_obs;
    int invalid = 0;
    Py_BEGIN_ALLOW_THREADS
    for (npy_intp i = 0; i < n; ++i) {
        npy_intp nd = 0;
        for (npy_intp j = 0; j < k; ++j) {
            npy_intp index = indices[i * k + j];
            if (index < 0 || index >= n_obs + n_sim) {
                invalid = 1;
                break;
            }
            nd += index >= n_obs;
        }
        if (invalid)
            break;
        double q = ((double)nd + 1.0) / ((double)k + 2.0);
        double denominator = 1.0 - rho - q * (1.0 - rho - rho / r);
        double numerator = q * rho / r;
        double se_q = sqrt(q * (1.0 - q) / ((double)k + 3.0));
        double first = se_q / q * (1.0 - rho);
        double second = stdev_rho / rho * (1.0 - q);
        s[i] = numerator / denominator;
        e[i] = numerator / (denominator * denominator) *
               sqrt(first * first + second * second);
    }
    Py_END_ALLOW_THREADS
    if (invalid) {
        PyErr_SetString(PyExc_ValueError, "neighbor index out of bounds");
        goto fail;
    }
    Py_DECREF(neighbors);
    return Py_BuildValue("NN", scores, errors);
fail:
    Py_XDECREF(neighbors);
    Py_XDECREF(scores);
    Py_XDECREF(errors);
    return NULL;
}

/* CSR indices may be int32 or int64; do not widen an entire sparse matrix. */
typedef struct { const void *data; int type; } IndexView;

static npy_int64 index_at(IndexView view, npy_intp i)
{
    return view.type == NPY_INT32 ? ((const npy_int32 *)view.data)[i]
                                 : ((const npy_int64 *)view.data)[i];
}

static void index_put(void *data, int type, npy_intp i, npy_int64 value)
{
    if (type == NPY_INT32)
        ((npy_int32 *)data)[i] = (npy_int32)value;
    else
        ((npy_int64 *)data)[i] = value;
}

/* First pass counts columns, second pass writes directly into the final CSC.
 * Unsigned integer addition reproduces NumPy's wraparound without signed UB. */
#define DEFINE_MERGE_ROW(NAME, TYPE, ADD)                                      \
static npy_intp merge_row_##NAME(const void *raw, IndexView indices,            \
        npy_intp a, npy_intp a_end, npy_intp b, npy_intp b_end,                 \
        void *output, void *rows, int out_type, npy_intp row, npy_intp *positions) \
{                                                                            \
    const TYPE *values = (const TYPE *)raw;                                   \
    npy_intp count = 0;                                                       \
    while (a < a_end || b < b_end) {                                         \
        TYPE value;                                                          \
        npy_int64 column;                                                    \
        if (b == b_end || (a < a_end && index_at(indices, a) < index_at(indices, b))) { \
            column = index_at(indices, a); value = values[a++];                \
        } else if (a == a_end || index_at(indices, b) < index_at(indices, a)) { \
            column = index_at(indices, b); value = values[b++];                \
        } else {                                                             \
            TYPE left = values[a++], right = values[b++];                     \
            column = index_at(indices, a - 1); value = (ADD);                 \
        }                                                                    \
        if (value != 0) {                                                    \
            if (output != NULL) {                                            \
                npy_intp position = positions[column]++;                     \
                ((TYPE *)output)[position] = value;                           \
                index_put(rows, out_type, position, row);                     \
            } else {                                                         \
                ++positions[column + 1];                                     \
            }                                                                \
            ++count;                                                         \
        }                                                                    \
    }                                                                        \
    return count;                                                            \
}

DEFINE_MERGE_ROW(int32, npy_int32, (npy_int32)((npy_uint32)left + (npy_uint32)right))
DEFINE_MERGE_ROW(int64, npy_int64, (npy_int64)((npy_uint64)left + (npy_uint64)right))
DEFINE_MERGE_ROW(float32, npy_float32, left + right)
DEFINE_MERGE_ROW(float64, npy_float64, left + right)
#undef DEFINE_MERGE_ROW

typedef npy_intp (*MergeRow)(const void *, IndexView, npy_intp, npy_intp,
                            npy_intp, npy_intp, void *, void *, int, npy_intp, npy_intp *);

static PyObject *simulate_pairs(PyObject *self, PyObject *args)
{
    PyObject *data_obj, *indices_obj, *ptr_obj, *parents_obj;
    Py_ssize_t n_cols;
    PyArrayObject *data = NULL, *indices = NULL, *ptr = NULL, *parents = NULL;
    PyArrayObject *out_data = NULL, *out_indices = NULL, *out_ptr = NULL, *counts = NULL;
    if (!PyArg_ParseTuple(args, "OOOOn", &data_obj, &indices_obj, &ptr_obj,
                          &parents_obj, &n_cols))
        return NULL;
    data = (PyArrayObject *)PyArray_CheckFromAny(data_obj, NULL, 0, 0,
                                               NPY_ARRAY_IN_ARRAY | NPY_ARRAY_NOTSWAPPED, NULL);
    indices = (PyArrayObject *)PyArray_CheckFromAny(indices_obj, NULL, 0, 0,
                                                  NPY_ARRAY_IN_ARRAY | NPY_ARRAY_NOTSWAPPED, NULL);
    ptr = (PyArrayObject *)PyArray_CheckFromAny(ptr_obj, NULL, 0, 0,
                                              NPY_ARRAY_IN_ARRAY | NPY_ARRAY_NOTSWAPPED, NULL);
    parents = (PyArrayObject *)PyArray_FROM_OTF(parents_obj, NPY_INTP, NPY_ARRAY_IN_ARRAY);
    if (!data || !indices || !ptr || !parents)
        goto fail;
    int type = PyArray_TYPE(data), index_type = PyArray_TYPE(indices), ptr_type = PyArray_TYPE(ptr);
    MergeRow merge;
    switch (type) {
        case NPY_INT32: merge = merge_row_int32; break;
        case NPY_INT64: merge = merge_row_int64; break;
        case NPY_FLOAT32: merge = merge_row_float32; break;
        case NPY_FLOAT64: merge = merge_row_float64; break;
        default:
            PyErr_SetString(PyExc_TypeError, "unsupported CSR data dtype");
            goto fail;
    }
    if ((index_type != NPY_INT32 && index_type != NPY_INT64) ||
            (ptr_type != NPY_INT32 && ptr_type != NPY_INT64) ||
            PyArray_NDIM(data) != 1 || PyArray_NDIM(indices) != 1 ||
            PyArray_NDIM(ptr) != 1 || PyArray_NDIM(parents) != 2 ||
            PyArray_DIM(parents, 1) != 2 || n_cols < 0 || n_cols == NPY_MAX_INTP) {
        PyErr_SetString(PyExc_ValueError, "invalid CSR buffers or parent array");
        goto fail;
    }
    IndexView columns = {PyArray_DATA(indices), index_type};
    IndexView offsets = {PyArray_DATA(ptr), ptr_type};
    npy_intp n_rows = PyArray_SIZE(ptr) - 1, nnz = PyArray_SIZE(data);
    npy_intp n_sim = PyArray_DIM(parents, 0);
    if (n_rows < 0 || PyArray_SIZE(indices) != nnz || index_at(offsets, 0) != 0 ||
            index_at(offsets, n_rows) != nnz || n_sim == NPY_MAX_INTP) {
        PyErr_SetString(PyExc_ValueError, "inconsistent CSR buffer lengths");
        goto fail;
    }
    for (npy_intp row = 0; row < n_rows; ++row) {
        npy_int64 start = index_at(offsets, row), stop = index_at(offsets, row + 1);
        if (start < 0 || start > stop || stop > nnz) {
            PyErr_SetString(PyExc_ValueError, "invalid CSR indptr");
            goto fail;
        }
        npy_int64 last = -1;
        for (npy_intp i = (npy_intp)start; i < stop; ++i) {
            npy_int64 column = index_at(columns, i);
            if (column <= last || column >= n_cols) {
                PyErr_SetString(PyExc_ValueError, "CSR rows must have sorted, unique, in-bounds columns");
                goto fail;
            }
            last = column;
        }
    }
    const npy_intp *pairs = (const npy_intp *)PyArray_DATA(parents);
    for (npy_intp i = 0; i < PyArray_SIZE(parents); ++i) {
        if (pairs[i] < 0 || pairs[i] >= n_rows) {
            PyErr_SetString(PyExc_ValueError, "parent index out of bounds");
            goto fail;
        }
    }
    npy_intp ptr_size = n_cols + 1;
    counts = (PyArrayObject *)PyArray_ZEROS(1, &ptr_size, NPY_INTP, 0);
    if (!counts)
        goto fail;
    npy_intp *p = (npy_intp *)PyArray_DATA(counts);
    const void *values = PyArray_DATA(data);
    int overflow = 0;
    npy_intp out_nnz = 0;
    Py_BEGIN_ALLOW_THREADS
    for (npy_intp row = 0; row < n_sim; ++row) {
        npy_intp a = pairs[2 * row], b = pairs[2 * row + 1];
        npy_intp count = merge(values, columns, index_at(offsets, a), index_at(offsets, a + 1),
                               index_at(offsets, b), index_at(offsets, b + 1), NULL, NULL, 0, row, p);
        if (count > NPY_MAX_INTP - out_nnz) { overflow = 1; break; }
        out_nnz += count;
    }
    Py_END_ALLOW_THREADS
    if (overflow) {
        PyErr_SetString(PyExc_OverflowError, "simulated matrix is too large");
        goto fail;
    }
    for (npy_intp j = 0; j < n_cols; ++j)
        p[j + 1] += p[j];
    int out_type = (out_nnz <= NPY_MAX_INT32 && n_sim <= NPY_MAX_INT32) ? NPY_INT32 : NPY_INT64;
    out_data = (PyArrayObject *)PyArray_SimpleNew(1, &out_nnz, type);
    out_indices = (PyArrayObject *)PyArray_SimpleNew(1, &out_nnz, out_type);
    out_ptr = (PyArrayObject *)PyArray_SimpleNew(1, &ptr_size, out_type);
    if (!out_data || !out_indices || !out_ptr)
        goto fail;
    for (npy_intp j = 0; j <= n_cols; ++j)
        index_put(PyArray_DATA(out_ptr), out_type, j, p[j]);
    void *output = PyArray_DATA(out_data), *output_rows = PyArray_DATA(out_indices);
    Py_BEGIN_ALLOW_THREADS
    for (npy_intp row = 0; row < n_sim; ++row) {
        npy_intp a = pairs[2 * row], b = pairs[2 * row + 1];
        merge(values, columns, index_at(offsets, a), index_at(offsets, a + 1),
              index_at(offsets, b), index_at(offsets, b + 1), output, output_rows, out_type, row, p);
    }
    Py_END_ALLOW_THREADS
    Py_DECREF(data); Py_DECREF(indices); Py_DECREF(ptr); Py_DECREF(parents); Py_DECREF(counts);
    return Py_BuildValue("NNN", out_data, out_indices, out_ptr);
fail:
    Py_XDECREF(data); Py_XDECREF(indices); Py_XDECREF(ptr); Py_XDECREF(parents);
    Py_XDECREF(out_data); Py_XDECREF(out_indices); Py_XDECREF(out_ptr); Py_XDECREF(counts);
    return NULL;
}

static PyMethodDef methods[] = {
    {"sparse_moments", sparse_moments, METH_VARARGS,
     "Mean and variance of canonical compressed sparse segments."},
    {"scale_rows", scale_rows, METH_VARARGS,
     "Scale CSC data using row indices."},
    {"doublet_scores", doublet_scores, METH_VARARGS,
     "Calculate Bayesian doublet scores and errors from neighbor indices."},
    {"simulate_pairs", simulate_pairs, METH_VARARGS,
     "Merge parent CSR rows directly into a simulated CSC matrix."},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef module = {
    PyModuleDef_HEAD_INIT, "_native", "Scrublet C numerical kernels.", -1, methods
};

PyMODINIT_FUNC PyInit__native(void)
{
    import_array();
    return PyModule_Create(&module);
}
