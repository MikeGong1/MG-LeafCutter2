#define PY_SSIZE_T_CLEAN
#include <Python.h>

/* The validation pass and the classifier intentionally tokenize GTF values
 * differently. Walk the selected fields without allocating every attribute. */
static PyObject *attributes(PyObject *args, int validate) {
    PyObject *text, *keys;
    if (!PyArg_ParseTuple(args, "UO!", &text, &PyTuple_Type, &keys)) return NULL;
    const Py_ssize_t nkeys = PyTuple_GET_SIZE(keys), n = PyUnicode_GET_LENGTH(text);
    const int kind = PyUnicode_KIND(text);
    const void *data = PyUnicode_DATA(text);
    unsigned present = 0;
    PyObject *out = validate ? NULL : PyTuple_New(nkeys);
    if (!validate && !out) return NULL;
    if (validate && nkeys > 2) {
        PyErr_SetString(PyExc_ValueError, "expected gene and transcript attributes");
        return NULL;
    }
#define CH(i) PyUnicode_READ(kind, data, (i))
#define SPACE(i) Py_UNICODE_ISSPACE(CH(i))
    for (Py_ssize_t pos = 0; pos < n;) {
        Py_ssize_t end = PyUnicode_FindChar(text, ';', pos, n, 1);
        if (end < 0) end = n;
        Py_ssize_t start = pos;
        pos = end + 1;
        while (start < end && SPACE(start)) ++start;
        if (start == end) continue;
        Py_ssize_t quote = validate ? PyUnicode_FindChar(text, '"', start, end, 1) : -1;
        Py_ssize_t keyend, val, last;
        if (quote >= 0) {
            keyend = quote;
            while (keyend > start && SPACE(keyend - 1)) --keyend;
            val = quote + 1;
            last = PyUnicode_FindChar(text, '"', val, end, 1);
            if (last < 0) last = end;
            while (val < last && SPACE(val)) ++val;
        } else {
            keyend = start;
            while (keyend < end && !SPACE(keyend)) ++keyend;
            val = keyend;
            while (val < end && SPACE(val)) ++val;
            if (val == end) continue;
            last = end;
        }
        for (Py_ssize_t i = 0; i < nkeys; ++i) {
            PyObject *key = PyTuple_GET_ITEM(keys, i);
            if (!PyUnicode_Check(key) || PyUnicode_GET_LENGTH(key) != keyend - start ||
                !PyUnicode_Tailmatch(text, key, start, keyend, -1)) continue;
            if (validate) {
                /* A later duplicate, including an empty quoted value, wins. */
                if (val < last) present |= 1u << i;
                else present &= ~(1u << i);
            } else {
                last = val;
                while (last < end && !SPACE(last)) ++last;
                while (val < last && CH(val) == '"') ++val;
                while (val < last && CH(last - 1) == '"') --last;
                PyObject *value = PyUnicode_Substring(text, val, last);
                if (!value) goto error;
                if (PyUnicode_FindChar(value, '"', 0, last - val, 1) >= 0) {
                    PyObject *clean = PyObject_CallMethod(value, "replace", "ss", "\"", "");
                    Py_DECREF(value);
                    if (!clean) goto error;
                    value = clean;
                }
                Py_XDECREF(PyTuple_GET_ITEM(out, i));
                PyTuple_SET_ITEM(out, i, value);
            }
        }
    }
#undef CH
#undef SPACE
    if (validate) return PyLong_FromUnsignedLong(present);
    for (Py_ssize_t i = 0; i < nkeys; ++i) {
        if (!PyTuple_GET_ITEM(out, i)) PyTuple_SET_ITEM(out, i, Py_NewRef(Py_None));
    }
    return out;
error:
    Py_DECREF(out);
    return NULL;
}

static PyObject *gtf_values(PyObject *self, PyObject *args) {
    return attributes(args, 0);
}

static PyObject *gtf_present(PyObject *self, PyObject *args) {
    return attributes(args, 1);
}

/* Only stop location/absence is consumed. Check all bases, including those
 * after the first stop, so noncanonical input still goes to Biopython. */
static PyObject *stop_distance(PyObject *self, PyObject *sequence) {
    if (!PyUnicode_Check(sequence)) {
        PyErr_SetString(PyExc_TypeError, "expected a sequence string");
        return NULL;
    }
    Py_ssize_t n = PyUnicode_GET_LENGTH(sequence);
    if (!PyUnicode_IS_ASCII(sequence) || n % 3) return PyLong_FromLong(-1);
    const Py_UCS1 *s = PyUnicode_1BYTE_DATA(sequence);
    Py_ssize_t first = n;
    for (Py_ssize_t i = 0; i < n; i += 3) {
        unsigned a = s[i] | 32, b = s[i + 1] | 32, c = s[i + 2] | 32;
#define DNA(x) ((x) == 'a' || (x) == 'c' || (x) == 'g' || (x) == 't')
        if (!DNA(a) || !DNA(b) || !DNA(c)) return PyLong_FromLong(-1);
#undef DNA
        if (a == 't' && ((b == 'a' && (c == 'a' || c == 'g')) ||
                         (b == 'g' && c == 'a')) && first == n)
            first = i;
    }
    if (first == n) Py_RETURN_NONE;
    return PyLong_FromSsize_t(n - first - 3);
}

static PyMethodDef methods[] = {
    {"gtf_values", gtf_values, METH_VARARGS, "Selected GTF attributes."},
    {"gtf_present", gtf_present, METH_VARARGS, "Presence of nonempty GTF attributes."},
    {"stop_distance", stop_distance, METH_O, "Coding bases after first stop."},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef mod = {
    PyModuleDef_HEAD_INIT, "_kernels", NULL, -1, methods
};

PyMODINIT_FUNC PyInit__kernels(void) {
    return PyModule_Create(&mod);
}
