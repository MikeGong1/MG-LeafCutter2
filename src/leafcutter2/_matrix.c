#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <string.h>

/* Format a cluster row from exact Python integers. Avoid allocating a "%s/%s"
 * object per cell, especially for the repeated zeroes in wide matrices. */
static PyObject *matrix_row(PyObject *self, PyObject *args) {
    PyObject *columns, *denoms, *numbers, *text, *counts = NULL, *space = NULL;
    Py_ssize_t row;
    int output_counts;
    if (!PyArg_ParseTuple(args, "O!nO!p", &PyList_Type, &columns, &row,
                          &PyList_Type, &denoms, &output_counts)) return NULL;
    Py_ssize_t n = PyList_GET_SIZE(columns), len = 0;
    if (n != PyList_GET_SIZE(denoms) || row < 0) {
        PyErr_SetString(PyExc_ValueError, "unaligned matrix row");
        return NULL;
    }
    numbers = PyList_New(n);
    if (!numbers) return NULL;
    PyObject *zero = PyUnicode_FromString("0");
    if (!zero) goto error;
    for (Py_ssize_t k = 0; k < n; ++k) {
        PyObject *col = PyList_GET_ITEM(columns, k), *den = PyList_GET_ITEM(denoms, k);
        if (!PyList_Check(col) || row >= PyList_GET_SIZE(col) ||
            !PyUnicode_Check(den) || !PyUnicode_IS_ASCII(den)) {
            PyErr_SetString(PyExc_TypeError, "expected integer column and decimal total");
            goto error;
        }
        PyObject *value = PyList_GET_ITEM(col, row);
        if (!PyLong_CheckExact(value)) {
            PyErr_SetString(PyExc_TypeError, "expected an integer count");
            goto error;
        }
        PyObject *num = PyObject_IsTrue(value) ? PyObject_Str(value) : Py_NewRef(zero);
        if (!num) goto error;
        PyList_SET_ITEM(numbers, k, num);
        Py_ssize_t width = PyUnicode_GET_LENGTH(num) + PyUnicode_GET_LENGTH(den) + 2;
        if (len > PY_SSIZE_T_MAX - width) {
            PyErr_NoMemory();
            goto error;
        }
        len += width;
    }
    if (output_counts) {
        space = PyUnicode_FromString(" ");
        if (!space) goto error;
        counts = PyUnicode_Join(space, numbers);
        if (!counts) goto error;
    } else {
        counts = Py_NewRef(Py_None);
    }
    text = PyUnicode_New(n ? len - 1 : 0, 127);
    if (!text) goto error;
    Py_UCS1 *p = PyUnicode_1BYTE_DATA(text);
    for (Py_ssize_t k = 0; k < n; ++k) {
        PyObject *num = PyList_GET_ITEM(numbers, k), *den = PyList_GET_ITEM(denoms, k);
        if (k) *p++ = ' ';
        Py_ssize_t a = PyUnicode_GET_LENGTH(num), b = PyUnicode_GET_LENGTH(den);
        memcpy(p, PyUnicode_1BYTE_DATA(num), a);
        p += a;
        *p++ = '/';
        memcpy(p, PyUnicode_1BYTE_DATA(den), b);
        p += b;
    }
    Py_DECREF(numbers);
    Py_DECREF(zero);
    Py_XDECREF(space);
    return Py_BuildValue("NN", text, counts);
error:
    Py_DECREF(numbers);
    Py_XDECREF(zero);
    Py_XDECREF(space);
    Py_XDECREF(counts);
    return NULL;
}

static PyMethodDef methods[] = {
    {"matrix_row", matrix_row, METH_VARARGS, "Format exact count and fraction strings."},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef mod = {
    PyModuleDef_HEAD_INIT, "_matrix", NULL, -1, methods
};

PyMODINIT_FUNC PyInit__matrix(void) {
    return PyModule_Create(&mod);
}
