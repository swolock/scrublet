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

static PyMethodDef methods[] = {
    {"sparse_moments", sparse_moments, METH_VARARGS,
     "Mean and variance of canonical compressed sparse segments."},
    {"scale_rows", scale_rows, METH_VARARGS,
     "Scale CSC data using row indices."},
    {"doublet_scores", doublet_scores, METH_VARARGS,
     "Calculate Bayesian doublet scores and errors from neighbor indices."},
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
