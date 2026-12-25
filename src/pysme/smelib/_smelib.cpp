#define PY_SSIZE_T_CLEAN
#define NPY_NO_DEPRECATED_API NPY_1_7_API_VERSION
#include <Python.h>
#include <numpy/ndarraytypes.h>
#include <numpy/arrayobject.h>
#include <cctype>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstring>

#ifdef _WIN32
#include <windows.h>
#else
#include <dlfcn.h>
#endif

// Header of the SME library
#include "sme_synth_faster.h"

#ifndef PYSME_SMELIB_VERSION_ID
#define PYSME_SMELIB_VERSION_ID "unknown"
#endif

// Everything else is considered an error
const char OK_response = '\0';

typedef const char *(*SME_ModelInputFunction)(int, void *[]);

static const char *legacy_model_input_capabilities =
    "PP:RHOX,PP:TAU,SPH:RHOX";

/* Resolve optional symbols from the library that supplied InputModel.  The
 * extension is also used with older SMElib binaries, so these symbols must
 * not be direct link references. */
static void *lookup_optional_smelib_symbol(const char *name)
{
#ifdef _WIN32
    /* &InputModel is the address of an import stub inside this extension, so
     * it does not identify the SME library: ask for the library, which is
     * loaded because this extension links against it, by its name. */
    HMODULE module = GetModuleHandleA("libsme-5.dll");
    if (module == NULL)
        return NULL;
    return reinterpret_cast<void *>(GetProcAddress(module, name));
#else
    static void *smelib_handle = NULL;
    static bool handle_initialized = false;
    if (handle_initialized)
        return smelib_handle == NULL ? NULL : dlsym(smelib_handle, name);

    handle_initialized = true;
    Dl_info info;
    if (dladdr(reinterpret_cast<void *>(
                   reinterpret_cast<uintptr_t>(&InputModel)), &info) == 0 ||
        info.dli_fname == NULL)
        return NULL;
    smelib_handle = dlopen(info.dli_fname, RTLD_LAZY | RTLD_LOCAL);
    if (smelib_handle == NULL)
        return NULL;
    return dlsym(smelib_handle, name);
#endif
}

static SME_ModelInputFunction lookup_optional_model_input(const char *name)
{
    return reinterpret_cast<SME_ModelInputFunction>(
        lookup_optional_smelib_symbol(name));
}

static const char *model_input_capabilities(void)
{
    SME_ModelInputFunction function =
        lookup_optional_model_input("GetModelInputCapabilities");
    if (function == NULL)
        return legacy_model_input_capabilities;
    const char *result = function(0, NULL);
    return (result != NULL && result[0] != '\0')
        ? result : legacy_model_input_capabilities;
}

static int parse_model_mode(PyObject *value, const char *name,
                            const char *zero_name, const char *one_name,
                            short *result)
{
    if (PyLong_Check(value))
    {
        long mode = PyLong_AsLong(value);
        if (PyErr_Occurred())
            return 0;
        if (mode == 0 || mode == 1)
        {
            *result = static_cast<short>(mode);
            return 1;
        }
    }
    else if (PyUnicode_Check(value) || PyBytes_Check(value))
    {
        const char *text = PyUnicode_Check(value)
            ? PyUnicode_AsUTF8(value) : PyBytes_AsString(value);
        if (text == NULL)
            return 0;
        char normalized[16];
        size_t length = strlen(text);
        if (length >= sizeof(normalized))
            length = sizeof(normalized) - 1;
        for (size_t i = 0; i < length; ++i)
            normalized[i] = static_cast<char>(toupper(
                static_cast<unsigned char>(text[i])));
        normalized[length] = '\0';
        if (strcmp(normalized, zero_name) == 0)
        {
            *result = 0;
            return 1;
        }
        if (strcmp(normalized, one_name) == 0)
        {
            *result = 1;
            return 1;
        }
    }
    PyErr_Format(PyExc_ValueError, "%s must be %s/%s or 0/1",
                 name, zero_name, one_name);
    return 0;
}

static int model_input_supports(const char *capabilities,
                                short geometry, short depth_scale)
{
    const char *geometry_name = geometry == 0 ? "PP" : "SPH";
    const char *depth_name = depth_scale == 0 ? "RHOX" : "TAU";
    char requested[16];
    snprintf(requested, sizeof(requested), "%s:%s", geometry_name, depth_name);
    const char *match = strstr(capabilities, requested);
    while (match != NULL)
    {
        const char before = match == capabilities ? ',' : match[-1];
        const char after = match[strlen(requested)];
        if ((match == capabilities || before == ',') &&
            (after == '\0' || after == ','))
            return 1;
        match = strstr(match + 1, requested);
    }
    return 0;
}

static char module_docstring[] =
    "This module provides a Python interface to the SME libary";

static char smelib_LibraryVersion_docstring[] = "Return SME library version";
static PyObject *smelib_LibraryVersion(PyObject *self, PyObject *args)
{
    const char *version;
    PyObject *ret;

    version = SMELibraryVersion(0, NULL);
    if (version == NULL)
        version = "";
    ret = PyUnicode_FromFormat(
        "%s [SMElib ref: %s]", version, PYSME_SMELIB_VERSION_ID
    );

    return ret;
}

static char smelib_GetDataFiles_docstring[] = "Return the required data files";
static PyObject *smelib_GetDataFiles(PyObject *self, PyObject *args)
{
    const char *datafiles;
    PyObject *ret;

    datafiles = GetDataFiles(0, NULL);
    ret = Py_BuildValue("s", datafiles);

    return ret;
}

static char smelib_GetLibraryPath_docstring[] = "Return the current data file directory";
static PyObject *smelib_GetLibraryPath(PyObject *self, PyObject *args)
{
    const char *path;
    PyObject *ret;

    path = GetLibraryPath(0, NULL);
    ret = Py_BuildValue("s", path);

    return ret;
}

static char smelib_SetLibraryPath_docstring[] = "Set the data file directory";
static PyObject *smelib_SetLibraryPath(PyObject *self, PyObject *args)
{
    char *path;
    IDL_STRING idl_path;
    const char *result = NULL;
    void *args_c[1];

    if (!PyArg_ParseTuple(args, "s", &path))
        return NULL;

    // Create IDL String
    idl_path.slen = strlen(path);
    idl_path.s = path;
    idl_path.stype = 0;

    // Pass to SMELIB
    args_c[0] = &idl_path;
    result = SetLibraryPath(1, args_c);

    // Check for errors
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    // Return the Ok
    Py_RETURN_NONE;
}

static char smelib_SetHlinopWarningMode_docstring[] = "Set HLINPROF->HLINOP warning mode";
static PyObject *smelib_SetHlinopWarningMode(PyObject *self, PyObject *args)
{
    int mode;
    void *args_c[1];
    const char *result = NULL;

    if (!PyArg_ParseTuple(args, "i", &mode))
        return NULL;

    args_c[0] = &mode;
    result = SetHlinopWarningMode(1, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;
}

static char smelib_GetHlinopWarnings_docstring[] = "Return and clear HLINPROF->HLINOP warnings";
static PyObject *smelib_GetHlinopWarnings(PyObject *self, PyObject *args)
{
    const char *result;
    (void)self;
    (void)args;

    result = GetHlinopWarnings(0, NULL);
    if (result == NULL || result[0] == OK_response)
        Py_RETURN_NONE;

    return Py_BuildValue("s", result);
}

static char smelib_InputWaveRange_docstring[] = "Read in Wavelength range";
static PyObject *smelib_InputWaveRange(PyObject *self, PyObject *args)
{
    const int n = 2;
    const char *result = NULL;
    void *args_c[n];
    double wmin, wmax;

    if (!PyArg_ParseTuple(args, "dd", &wmin, &wmax))
        return NULL;

    args_c[0] = &wmin;
    args_c[1] = &wmax;
    result = InputWaveRange(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;
}

static char smelib_SetVWscale_docstring[] = "Set van der Waals scaling factor";
static PyObject *smelib_SetVWscale(PyObject *self, PyObject *args)
{
    const int n = 1;
    const char *result = NULL;
    void *args_c[n];
    double vwscale;

    if (!PyArg_ParseTuple(args, "d", &vwscale))
        return NULL;

    args_c[0] = &vwscale;
    result = SetVWscale(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;
}

static char smelib_SetH2broad_docstring[] = "Set flag for H2 molecule";
static PyObject *smelib_SetH2broad(PyObject *self, PyObject *args)
{
    const int n = 0;
    const char *result = NULL;
    void **args_c = NULL;

    result = SetH2broad(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;
}

static char smelib_ClearH2broad_docstring[] = "Clear flag for H2 molecule";
static PyObject *smelib_ClearH2broad(PyObject *self, PyObject *args)
{
    const int n = 0;
    const char *result = NULL;
    void **args_c = NULL;

    result = ClearH2broad(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;
}

static char smelib_SetLineInfoMode_docstring[] = "Set handling mode for precomputed line info";
static PyObject *smelib_SetLineInfoMode(PyObject *self, PyObject *args)
{
    const int n = 1;
    const char *result = NULL;
    void *args_c[n];
    int mode = 0;

    if (!PyArg_ParseTuple(args, "i", &mode))
        return NULL;

    args_c[0] = &mode;
    result = SetLineInfoMode(n, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;
}

static char smelib_SetAdaptiveTransferGridMode_docstring[] =
    "Select batched or legacy adaptive transfer";
static PyObject *smelib_SetAdaptiveTransferGridMode(PyObject *self, PyObject *args)
{
    const int n = 1;
    const char *result = NULL;
    void *args_c[n];
    int mode = 0;

    if (!PyArg_ParseTuple(args, "i", &mode))
        return NULL;

    args_c[0] = &mode;
    result = SetAdaptiveTransferGridMode(n, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;
}

static char smelib_SelectStrongLinesByBins_docstring[] =
    "Select strong lines by cumulative metric within wavelength bins";
static PyObject *smelib_SelectStrongLinesByBins(PyObject *self, PyObject *args)
{
    const char *result = NULL;
    PyObject *wavelength_obj = NULL, *metric_obj = NULL, *valid_obj = NULL;
    PyArrayObject *wavelength_arr = NULL, *metric_arr = NULL;
    PyArrayObject *valid_arr = NULL, *strong_arr = NULL;
    void *args_c[7];
    npy_intp dims[1];
    int nlines = 0;
    double bin_width = 0.0, threshold = 0.0;

    if (!PyArg_ParseTuple(args, "OOOdd", &wavelength_obj, &metric_obj, &valid_obj,
                          &bin_width, &threshold))
        return NULL;

    wavelength_arr = (PyArrayObject *)PyArray_FROM_OTF(
        wavelength_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    metric_arr = (PyArrayObject *)PyArray_FROM_OTF(
        metric_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    valid_arr = (PyArrayObject *)PyArray_FROM_OTF(
        valid_obj, NPY_UBYTE, NPY_ARRAY_IN_ARRAY);
    if (wavelength_arr == NULL || metric_arr == NULL || valid_arr == NULL)
        goto fail;

    if (PyArray_NDIM(wavelength_arr) != 1 || PyArray_NDIM(metric_arr) != 1 ||
        PyArray_NDIM(valid_arr) != 1)
    {
        PyErr_SetString(PyExc_ValueError,
                        "Expected 1D arrays for wavelength, metric, and valid_mask");
        goto fail;
    }

    nlines = (int)PyArray_DIM(wavelength_arr, 0);
    if ((int)PyArray_DIM(metric_arr, 0) != nlines ||
        (int)PyArray_DIM(valid_arr, 0) != nlines)
    {
        PyErr_SetString(PyExc_ValueError,
                        "Expected wavelength, metric, and valid_mask to have same length");
        goto fail;
    }

    dims[0] = nlines;
    strong_arr = (PyArrayObject *)PyArray_ZEROS(1, dims, NPY_UBYTE, 0);
    if (strong_arr == NULL)
        goto fail;

    args_c[0] = &nlines;
    args_c[1] = PyArray_DATA(wavelength_arr);
    args_c[2] = PyArray_DATA(metric_arr);
    args_c[3] = PyArray_DATA(valid_arr);
    args_c[4] = &bin_width;
    args_c[5] = &threshold;
    args_c[6] = PyArray_DATA(strong_arr);
    result = SelectStrongLinesByBins(7, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        goto fail;
    }

    Py_DECREF(wavelength_arr);
    Py_DECREF(metric_arr);
    Py_DECREF(valid_arr);
    return (PyObject *)strong_arr;

fail:
    Py_XDECREF(wavelength_arr);
    Py_XDECREF(metric_arr);
    Py_XDECREF(valid_arr);
    Py_XDECREF(strong_arr);
    return NULL;
}

static char smelib_SetContinuumScatteringSourceMode_docstring[] = "Select continuum source mode 0, 1, or 2 for plane-parallel and spherical transfer";
static PyObject *smelib_SetContinuumScatteringSourceMode(PyObject *self, PyObject *args)
{
    const int n = 1;
    const char *result = NULL;
    void *args_c[n];
    int mode = 0;

    if (!PyArg_ParseTuple(args, "i", &mode))
        return NULL;

    args_c[0] = &mode;
    result = SetContinuumScatteringSourceMode(n, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;
}

static char smelib_SetContinuumOpacityGrid_docstring[] =
    "Configure exact, adaptive, or fixed continuum-opacity interpolation";
static PyObject *smelib_SetContinuumOpacityGrid(PyObject *self, PyObject *args)
{
    const int n = 4;
    const char *result = NULL;
    void *args_c[n];
    int mode = 0;
    double base_step = 1.0, rtol = 1.e-3, min_step = 1.e-3;

    if (!PyArg_ParseTuple(args, "iddd", &mode, &base_step, &rtol, &min_step))
        return NULL;
    args_c[0] = &mode;
    args_c[1] = &base_step;
    args_c[2] = &rtol;
    args_c[3] = &min_step;
    result = SetContinuumOpacityGrid(n, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }
    Py_RETURN_NONE;
}

static char smelib_GetContinuumOpacityGridStats_docstring[] =
    "Return continuum-opacity grid query and refinement counters";
static PyObject *smelib_GetContinuumOpacityGridStats(PyObject *self, PyObject *args)
{
    const int n = 5;
    const char *result = NULL;
    void *args_c[n];
    unsigned long long queries = 0, exact_calls = 0, nodes = 0, refined = 0;
    double max_test_error = 0.0;

    args_c[0] = &queries;
    args_c[1] = &exact_calls;
    args_c[2] = &nodes;
    args_c[3] = &refined;
    args_c[4] = &max_test_error;
    result = GetContinuumOpacityGridStats(n, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }
    return Py_BuildValue("(KKKKd)", queries, exact_calls, nodes, refined,
                         max_test_error);
}

static char smelib_SetHydrogenProfileMode_docstring[] = "Hydrogen line profiles: 1 convolved (default), 0 earlier";
static PyObject *smelib_SetHydrogenProfileMode(PyObject *self, PyObject *args)
{
    int mode;
    void *args_c[1];
    const char *result = NULL;

    if (!PyArg_ParseTuple(args, "i", &mode))
        return NULL;

    args_c[0] = &mode;
    result = SetHydrogenProfileMode(1, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;
}

static char smelib_GetHydrogenProfileMode_docstring[] = "Current hydrogen line profile mode";
static PyObject *smelib_GetHydrogenProfileMode(PyObject *self, PyObject *args)
{
    (void)self;
    (void)args;
    return Py_BuildValue("i", GetHydrogenProfileMode());
}

static char smelib_SetHydrogenOccupation_docstring[] = "H level occupation probabilities: mode (0 off, 1 on), neutral_scale";
static PyObject *smelib_SetHydrogenOccupation(PyObject *self, PyObject *args)
{
    int mode;
    double scale = 0.0;
    void *args_c[2];
    const char *result = NULL;

    if (!PyArg_ParseTuple(args, "i|d", &mode, &scale))
        return NULL;

    args_c[0] = &mode;
    args_c[1] = &scale;
    result = SetHydrogenOccupation(2, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;
}

static char smelib_GetHydrogenOccupationMode_docstring[] = "Current occupation-probability mode";
static PyObject *smelib_GetHydrogenOccupationMode(PyObject *self, PyObject *args)
{
    (void)self;
    (void)args;
    return Py_BuildValue("i", GetHydrogenOccupationMode());
}

static char smelib_SetHydrogenTB09_docstring[] = "Stehle -> TB09 blending of H10-H22: mode, DLO, DHI, table path";
static PyObject *smelib_SetHydrogenTB09(PyObject *self, PyObject *args)
{
    int mode = 0;
    double dlo = 2.0, dhi = 1.5;
    char *path = (char *)"";
    IDL_STRING idl_path;
    const char *result = NULL;
    void *args_c[4];

    if (!PyArg_ParseTuple(args, "i|dds", &mode, &dlo, &dhi, &path))
        return NULL;
    idl_path.slen = strlen(path);
    idl_path.s = path;
    idl_path.stype = 0;
    args_c[0] = &mode;
    args_c[1] = &dlo;
    args_c[2] = &dhi;
    args_c[3] = &idl_path;
    result = SetHydrogenTB09(4, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }
    Py_RETURN_NONE;
}

static char smelib_GetHydrogenTB09Mode_docstring[] = "Stehle -> TB09 blending mode";
static PyObject *smelib_GetHydrogenTB09Mode(PyObject *self, PyObject *args)
{
    (void)self;
    (void)args;
    return Py_BuildValue("i", GetHydrogenTB09Mode());
}

static char smelib_SetWavelengthMedium_docstring[] = "Wavelength medium: air or vac";
static PyObject *smelib_SetWavelengthMedium(PyObject *self, PyObject *args)
{
    char *medium;
    IDL_STRING idl_medium;
    const char *result = NULL;
    void *args_c[1];

    if (!PyArg_ParseTuple(args, "s", &medium))
        return NULL;
    idl_medium.slen = strlen(medium);
    idl_medium.s = medium;
    idl_medium.stype = 0;
    args_c[0] = &idl_medium;
    result = SetWavelengthMedium(1, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }
    Py_RETURN_NONE;
}

static char smelib_GetWavelengthMedium_docstring[] = "Wavelength medium: air, vac or unset";
static PyObject *smelib_GetWavelengthMedium(PyObject *self, PyObject *args)
{
    (void)self;
    (void)args;
    return Py_BuildValue("s", GetWavelengthMedium(0, NULL));
}

static char smelib_SetEosWarmStartMode_docstring[] = "Scope exact EOS history reuse to a fit lifecycle";
static PyObject *smelib_SetEosWarmStartMode(PyObject *self, PyObject *args)
{
    const int n = 1;
    const char *result = NULL;
    void *args_c[n];
    int mode = 0;

    if (!PyArg_ParseTuple(args, "i", &mode))
        return NULL;

    args_c[0] = &mode;
    result = SetEosWarmStartMode(n, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;
}

static char smelib_InputLinePrecomputedInfo_docstring[] = "Input precomputed line ranges and strong mask";
static PyObject *smelib_InputLinePrecomputedInfo(PyObject *self, PyObject *args)
{
    const char *result = NULL;
    PyObject *range_s_obj = NULL, *range_e_obj = NULL, *strong_obj = NULL, *depth_obj = NULL;
    PyArrayObject *range_s_arr = NULL, *range_e_arr = NULL, *strong_arr = NULL, *depth_arr = NULL;
    void *args_c[5];
    int n = 4;
    int nlines = 0;

    if (!PyArg_ParseTuple(args, "OOO|O", &range_s_obj, &range_e_obj, &strong_obj, &depth_obj))
        return NULL;

    range_s_arr = (PyArrayObject *)PyArray_FROM_OTF(range_s_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    range_e_arr = (PyArrayObject *)PyArray_FROM_OTF(range_e_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    strong_arr = (PyArrayObject *)PyArray_FROM_OTF(strong_obj, NPY_UBYTE, NPY_ARRAY_IN_ARRAY);
    if (range_s_arr == NULL || range_e_arr == NULL || strong_arr == NULL)
        goto fail;

    if (PyArray_NDIM(range_s_arr) != 1 || PyArray_NDIM(range_e_arr) != 1 || PyArray_NDIM(strong_arr) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected 1D arrays for range_s, range_e, and strong_mask");
        goto fail;
    }

    nlines = (int)PyArray_DIM(range_s_arr, 0);
    if ((int)PyArray_DIM(range_e_arr, 0) != nlines || (int)PyArray_DIM(strong_arr, 0) != nlines)
    {
        PyErr_SetString(PyExc_ValueError, "Expected range_s, range_e, and strong_mask to have same length");
        goto fail;
    }

    args_c[0] = &nlines;
    args_c[1] = PyArray_DATA(range_s_arr);
    args_c[2] = PyArray_DATA(range_e_arr);
    args_c[3] = PyArray_DATA(strong_arr);

    if (depth_obj != NULL && depth_obj != Py_None)
    {
        depth_arr = (PyArrayObject *)PyArray_FROM_OTF(depth_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
        if (depth_arr == NULL)
            goto fail;
        if (PyArray_NDIM(depth_arr) != 1)
        {
            PyErr_SetString(PyExc_ValueError, "Expected 1D array for central_depth");
            goto fail;
        }
        if ((int)PyArray_DIM(depth_arr, 0) != nlines)
        {
            PyErr_SetString(PyExc_ValueError, "Expected central_depth to have same length as line ranges");
            goto fail;
        }
        args_c[4] = PyArray_DATA(depth_arr);
        n = 5;
    }

    result = InputLinePrecomputedInfo(n, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        goto fail;
    }

    Py_XDECREF(range_s_arr);
    Py_XDECREF(range_e_arr);
    Py_XDECREF(strong_arr);
    Py_XDECREF(depth_arr);
    Py_RETURN_NONE;

fail:
    Py_XDECREF(range_s_arr);
    Py_XDECREF(range_e_arr);
    Py_XDECREF(strong_arr);
    Py_XDECREF(depth_arr);
    return NULL;
}

static char smelib_InputLineList_docstring[] = "Read in line list";
static PyObject *smelib_InputLineList(PyObject *self, PyObject *args)
{
    const int n = 3;
    const char *result = NULL;
    void *args_c[n];
    int nlines = 0, nchar = 0;
    PyObject *species_obj = NULL, *linelist_obj = NULL;
    PyArrayObject *species_array = NULL, *linelist_array = NULL;
    IDL_STRING *species = NULL;
    char *species_data = NULL;
    double *linelist = NULL;

    if (!PyArg_ParseTuple(args, "OO", &species_obj, &linelist_obj))
        return NULL;

    // Convert to Numpy arrays
    species_array = (PyArrayObject *)PyArray_FROM_OTF(species_obj, NPY_STRING, NPY_ARRAY_IN_ARRAY);
    linelist_array = (PyArrayObject *)PyArray_FROM_OTF(linelist_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);

    // Check if that worked
    if (species_array == NULL || linelist_array == NULL)
    {
        goto fail;
    }

    // Check dimensions
    if (PyArray_NDIM(species_array) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected species array of ndim == 1");
        goto fail;
    }
    if (PyArray_NDIM(linelist_array) != 2)
    {
        PyErr_SetString(PyExc_ValueError, "Expected linelist of ndim == 2");
        goto fail;
    }
    // Get sizes
    nlines = PyArray_DIM(species_array, 0);
    nchar = PyArray_ITEMSIZE(species_array);

    if (PyArray_DIM(linelist_array, 0) != 8)
    {
        PyErr_SetString(PyExc_ValueError, "Expected linelist to have 8 values");
        goto fail;
    }
    if (PyArray_DIM(linelist_array, 1) != nlines)
    {
        PyErr_SetString(PyExc_ValueError, "Expected both arrays to have the same length");
        goto fail;
    }

    // Get the pointers to pass to SMELIB
    linelist = (double *)PyArray_DATA(linelist_array);
    species_data = (char *)PyArray_DATA(species_array);
    species = (IDL_STRING *)malloc(nlines * sizeof(IDL_STRING));

    for (int i = 0; i < nlines; i++)
    {
        species[i].slen = nchar;
        species[i].s = &(species_data[nchar * i]);
        species[i].stype = 0;
    }

    args_c[0] = &nlines;
    args_c[1] = species;
    args_c[2] = linelist;
    result = InputLineList(n, args_c);

    free(species);
    Py_DECREF(species_array);
    Py_DECREF(linelist_array);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;

fail:
    Py_XDECREF(species_array);
    Py_XDECREF(linelist_array);
    return NULL;
}

static char smelib_OutputLineList_docstring[] = "Return line list";
static PyObject *smelib_OutputLineList(PyObject *self, PyObject *args)
{
    const int n = 2;
    const char *result = NULL;
    void *args_c[n];
    int nlines;
    double *linelist = NULL;
    PyArrayObject *linelist_array;

    nlines = GetNLINES();

    npy_intp dims[2] = {nlines, 6};
    linelist_array = (PyArrayObject *)PyArray_SimpleNew(2, dims, NPY_DOUBLE);
    linelist = (double *)PyArray_DATA(linelist_array);

    args_c[0] = &nlines;
    args_c[1] = linelist;
    result = OutputLineList(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        Py_DecRef((PyObject *)linelist_array);
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    return (PyObject *)linelist_array;
}

static char smelib_UpdateLineList_docstring[] = "Change line list parameters";
static PyObject *smelib_UpdateLineList(PyObject *self, PyObject *args)
{
    const int n = 4;
    const char *result = NULL;
    void *args_c[n];
    int nlines;
    int nchar;
    double *linelist = NULL;
    IDL_STRING *species = NULL;
    int *index = NULL;
    PyObject *linelist_obj = NULL, *species_obj = NULL, *index_obj = NULL;
    PyArrayObject *linelist_array = NULL, *species_array = NULL, *index_array = NULL;
    char *species_data = NULL;

    if (!PyArg_ParseTuple(args, "OOO", &species_obj, &linelist_obj, &index_obj))
        return NULL;

    // Convert to Numpy arrays
    species_array = (PyArrayObject *)PyArray_FROM_OTF(species_obj, NPY_STRING, NPY_ARRAY_IN_ARRAY);
    linelist_array = (PyArrayObject *)PyArray_FROM_OTF(linelist_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    index_array = (PyArrayObject *)PyArray_FROM_OTF(index_obj, NPY_INT, NPY_ARRAY_IN_ARRAY);

    if (species_array == NULL || linelist_array == NULL || index_array == NULL)
    {
        goto fail;
    }

    // Check dimensions
    if (PyArray_NDIM(species_array) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected species array of ndim == 1");
        goto fail;
    }
    if (PyArray_NDIM(linelist_array) != 2)
    {
        PyErr_SetString(PyExc_ValueError, "Expected linelist of ndim == 2");
        goto fail;
    }
    if (PyArray_NDIM(index_array) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected index array of ndim == 1");
        goto fail;
    }

    // Get sizes
    nlines = PyArray_DIM(species_array, 0);
    nchar = PyArray_ITEMSIZE(species_array);

    // Check sizes
    if (PyArray_DIM(linelist_array, 0) != 8)
    {
        PyErr_SetString(PyExc_ValueError, "Expected linelist to have 8 values");
        goto fail;
    }
    if (PyArray_DIM(linelist_array, 1) != nlines)
    {
        PyErr_SetString(PyExc_ValueError, "Expected all arrays to have the same length");
        goto fail;
    }
    if (PyArray_DIM(index_array, 0) != nlines)
    {
        PyErr_SetString(PyExc_ValueError, "Expected all arrays to have the same length");
        goto fail;
    }

    // Get the pointers to pass to SMELIB
    linelist = (double *)PyArray_DATA(linelist_array);
    species_data = (char *)PyArray_DATA(species_array);
    index = (int *)PyArray_DATA(index_array);
    species = (IDL_STRING *)malloc(nlines * sizeof(IDL_STRING));

    for (int i = 0; i < nlines; i++)
    {
        species[i].slen = nchar;
        species[i].s = &species_data[nchar * i];
        species[i].stype = 0;
    }

    args_c[0] = &nlines;
    args_c[1] = species;
    args_c[2] = linelist;
    args_c[3] = index;
    result = UpdateLineList32(n, args_c);

    free(species);
    Py_XDECREF(species_array);
    Py_XDECREF(linelist_array);
    Py_XDECREF(index_array);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;

fail:
    Py_XDECREF(species_array);
    Py_XDECREF(linelist_array);
    Py_XDECREF(index_array);
    return NULL;
}

static char smelib_InputModel_docstring[] = "Read in model atmosphere";
static PyObject *smelib_InputModel(PyObject *self, PyObject *args, PyObject *kwds)
{
    int n = 14;
    void *args_c[14];
    const char *result = NULL;
    double teff, grav, wlstd, radius = NAN;
    char *motype;
    IDL_STRING motype_idl;
    short nrhox;
    PyObject *opflag_obj = NULL, *depth_obj = NULL, *temp_obj = NULL;
    PyObject *xne_obj = NULL, *xna_obj = NULL, *rho_obj = NULL, *vt_obj = NULL;
    PyObject *height_obj = NULL;

    PyArrayObject *opflag_arr = NULL, *depth_arr = NULL, *temp_arr = NULL;
    PyArrayObject *xne_arr = NULL, *xna_arr = NULL, *rho_arr = NULL, *vt_arr = NULL;
    PyArrayObject *height_arr = NULL;

    // Need to make this constant because C++ needs it
    // but we cast to non constant and trust Python
    static const char *keywords[] = {"teff", "grav", "wlstd", "motype", "opflag",
                                     "depth", "temp", "xne", "xna", "rho", "vt", "radius", "height", NULL};
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "dddsOOOOOOO|dO", const_cast<char **>(keywords),
                                     &teff, &grav, &wlstd, &motype, &opflag_obj, &depth_obj, &temp_obj,
                                     &xne_obj, &xna_obj, &rho_obj, &vt_obj, &radius, &height_obj))
        return NULL;

    // Convert to Numpy arrays
    opflag_arr = (PyArrayObject *)PyArray_FROM_OTF(opflag_obj, NPY_SHORT, NPY_ARRAY_IN_ARRAY);
    depth_arr = (PyArrayObject *)PyArray_FROM_OTF(depth_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    temp_arr = (PyArrayObject *)PyArray_FROM_OTF(temp_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    xna_arr = (PyArrayObject *)PyArray_FROM_OTF(xna_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    xne_arr = (PyArrayObject *)PyArray_FROM_OTF(xne_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    rho_arr = (PyArrayObject *)PyArray_FROM_OTF(rho_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    vt_arr = (PyArrayObject *)PyArray_FROM_OTF(vt_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);

    if (opflag_arr == NULL || depth_arr == NULL || temp_arr == NULL || xna_arr == NULL ||
        xne_arr == NULL || rho_arr == NULL || vt_arr == NULL)
    {
        goto fail;
    }

    // Only if given
    if (height_obj != NULL && height_obj != Py_None)
    {
        height_arr = (PyArrayObject *)PyArray_FROM_OTF(height_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
        if (height_arr == NULL)
        {
            goto fail;
        }
    }

    if (PyArray_NDIM(opflag_arr) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected opflag array of ndim == 1");
        goto fail;
    }
    if (PyArray_NDIM(depth_arr) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected depth of ndim == 1");
        goto fail;
    }
    if (PyArray_NDIM(temp_arr) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected temp array of ndim == 1");
        goto fail;
    }
    if (PyArray_NDIM(xna_arr) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected XNA array of ndim == 1");
        goto fail;
    }
    if (PyArray_NDIM(xne_arr) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected XNE array of ndim == 1");
        goto fail;
    }
    if (PyArray_NDIM(rho_arr) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected rho array of ndim == 1");
        goto fail;
    }
    if (PyArray_NDIM(vt_arr) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected v_turb array of ndim == 1");
        goto fail;
    }
    if (height_arr != NULL)
    {
        if (PyArray_NDIM(height_arr) != 1)
        {
            PyErr_SetString(PyExc_ValueError, "Expected height array of ndim == 1");
            goto fail;
        }
    }

    // Get size
    nrhox = PyArray_DIM(depth_arr, 0);

    // Check size
    if (PyArray_DIM(opflag_arr, 0) != 20)
    {
        PyErr_SetString(PyExc_ValueError, "Expected opflag array of size 20");
        goto fail;
    }
    if (PyArray_DIM(depth_arr, 0) != nrhox)
    {
        PyErr_SetString(PyExc_ValueError, "Expected depth of the same size");
        goto fail;
    }
    if (PyArray_DIM(temp_arr, 0) != nrhox)
    {
        PyErr_SetString(PyExc_ValueError, "Expected temp array of the same size");
        goto fail;
    }
    if (PyArray_DIM(xna_arr, 0) != nrhox)
    {
        PyErr_SetString(PyExc_ValueError, "Expected XNA array of the same size");
        goto fail;
    }
    if (PyArray_DIM(xne_arr, 0) != nrhox)
    {
        PyErr_SetString(PyExc_ValueError, "Expected XNE array of the same size");
        goto fail;
    }
    if (PyArray_DIM(rho_arr, 0) != nrhox)
    {
        PyErr_SetString(PyExc_ValueError, "Expected rho array of the same size");
        goto fail;
    }
    if (PyArray_DIM(vt_arr, 0) != nrhox)
    {
        PyErr_SetString(PyExc_ValueError, "Expected v_turb array of the same size");
        goto fail;
    }
    if (height_arr != NULL)
    {
        if (PyArray_DIM(height_arr, 0) != nrhox)
        {
            PyErr_SetString(PyExc_ValueError, "Expected height array of the same size");
            goto fail;
        }
    }

    // Convert to IDL string
    motype_idl.s = motype;
    motype_idl.slen = strlen(motype);
    motype_idl.stype = 0;

    if (strcmp(motype, "SPH") == 0)
    {
        if (isnan(radius) || height_arr == NULL)
        {
            PyErr_SetString(PyExc_ValueError, "Model type is SPH but no height and/or radius are given");
            goto fail;
        }
        args_c[0] = &nrhox;
        args_c[1] = &teff;
        args_c[2] = &grav;
        args_c[3] = &wlstd;
        args_c[4] = &motype_idl;
        args_c[5] = &radius;
        args_c[6] = (short *)PyArray_DATA(opflag_arr);
        args_c[7] = (double *)PyArray_DATA(depth_arr);
        args_c[8] = (double *)PyArray_DATA(temp_arr);
        args_c[9] = (double *)PyArray_DATA(xne_arr);
        args_c[10] = (double *)PyArray_DATA(xna_arr);
        args_c[11] = (double *)PyArray_DATA(rho_arr);
        args_c[12] = (double *)PyArray_DATA(vt_arr);
        args_c[13] = (double *)PyArray_DATA(height_arr);
        n = 14;
    }
    else
    {
        args_c[0] = &nrhox;
        args_c[1] = &teff;
        args_c[2] = &grav;
        args_c[3] = &wlstd;
        args_c[4] = &motype_idl;
        args_c[5] = (short *)PyArray_DATA(opflag_arr);
        args_c[6] = (double *)PyArray_DATA(depth_arr);
        args_c[7] = (double *)PyArray_DATA(temp_arr);
        args_c[8] = (double *)PyArray_DATA(xne_arr);
        args_c[9] = (double *)PyArray_DATA(xna_arr);
        args_c[10] = (double *)PyArray_DATA(rho_arr);
        args_c[11] = (double *)PyArray_DATA(vt_arr);
        n = 12;
    }

    result = InputModel(n, args_c);

    Py_XDECREF(opflag_arr);
    Py_XDECREF(depth_arr);
    Py_XDECREF(temp_arr);
    Py_XDECREF(xna_arr);
    Py_XDECREF(xne_arr);
    Py_XDECREF(rho_arr);
    Py_XDECREF(vt_arr);
    Py_XDECREF(height_arr);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;

fail:
    Py_XDECREF(opflag_arr);
    Py_XDECREF(depth_arr);
    Py_XDECREF(temp_arr);
    Py_XDECREF(xna_arr);
    Py_XDECREF(xne_arr);
    Py_XDECREF(rho_arr);
    Py_XDECREF(vt_arr);
    Py_XDECREF(height_arr);
    return NULL;
}

static char smelib_GetModelInputCapabilities_docstring[] =
    "Return supported geometry/depth-scale model inputs";
static PyObject *smelib_GetModelInputCapabilities(PyObject *self, PyObject *args)
{
    return PyUnicode_FromString(model_input_capabilities());
}

static char smelib_GetContinuumScatteringCapabilities_docstring[] =
    "Return the regimes supported by continuum-scattering mode 2";
static PyObject *smelib_GetContinuumScatteringCapabilities(PyObject *self, PyObject *args)
{
    SME_ModelInputFunction function =
        lookup_optional_model_input("GetContinuumScatteringCapabilities");
    const char *result = function == NULL ? NULL : function(0, NULL);
    return PyUnicode_FromString(result == NULL || result[0] == '\0' ? "LTE" : result);
}

static char smelib_InputModelEx_docstring[] =
    "Read a model atmosphere with explicit geometry and depth scale";
static PyObject *smelib_InputModelEx(PyObject *self, PyObject *args,
                                     PyObject *kwds)
{
    SME_ModelInputFunction function =
        lookup_optional_model_input("InputModelEx");
    if (function == NULL)
    {
        PyErr_SetString(
            PyExc_RuntimeError,
            "SMElib does not support InputModelEx; supported model inputs are "
            "PP:RHOX,PP:TAU,SPH:RHOX");
        return NULL;
    }

    double teff, grav, wlstd, radius = 0.0;
    short geometry, depth_scale, nrhox;
    PyObject *geometry_obj = NULL, *depth_scale_obj = NULL;
    PyObject *opflag_obj = NULL, *depth_obj = NULL, *temp_obj = NULL;
    PyObject *xne_obj = NULL, *xna_obj = NULL, *rho_obj = NULL, *vt_obj = NULL;
    PyObject *height_obj = NULL;
    PyArrayObject *opflag_arr = NULL, *depth_arr = NULL, *temp_arr = NULL;
    PyArrayObject *xne_arr = NULL, *xna_arr = NULL, *rho_arr = NULL, *vt_arr = NULL;
    PyArrayObject *height_arr = NULL;
    const char *result = NULL;
    void *args_c[15];
    npy_intp depth_count = 0;
    static const char *keywords[] = {
        "teff", "grav", "wlstd", "geometry", "depth_scale", "opflag",
        "depth", "temp", "xne", "xna", "rho", "vt", "radius", "height", NULL};

    if (!PyArg_ParseTupleAndKeywords(
            args, kwds, "dddOOOOOOOOO|dO",
            const_cast<char **>(keywords), &teff, &grav, &wlstd,
            &geometry_obj, &depth_scale_obj, &opflag_obj, &depth_obj,
            &temp_obj, &xne_obj, &xna_obj, &rho_obj, &vt_obj, &radius,
            &height_obj))
        return NULL;

    if (!parse_model_mode(geometry_obj, "geometry", "PP", "SPH", &geometry) ||
        !parse_model_mode(depth_scale_obj, "depth_scale", "RHOX", "TAU",
                          &depth_scale))
        goto fail;
    if (!model_input_supports(model_input_capabilities(), geometry, depth_scale))
    {
        PyErr_Format(
            PyExc_RuntimeError,
            "SMElib does not advertise InputModelEx support for %s:%s; "
            "supported model inputs are %s",
            geometry == 0 ? "PP" : "SPH", depth_scale == 0 ? "RHOX" : "TAU",
            model_input_capabilities());
        goto fail;
    }
    if (teff <= 0)
    {
        PyErr_SetString(PyExc_ValueError, "Temperature must be positive (unit is Kelvin)");
        goto fail;
    }

    opflag_arr = (PyArrayObject *)PyArray_FROM_OTF(opflag_obj, NPY_SHORT, NPY_ARRAY_IN_ARRAY);
    depth_arr = (PyArrayObject *)PyArray_FROM_OTF(depth_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    temp_arr = (PyArrayObject *)PyArray_FROM_OTF(temp_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    xne_arr = (PyArrayObject *)PyArray_FROM_OTF(xne_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    xna_arr = (PyArrayObject *)PyArray_FROM_OTF(xna_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    rho_arr = (PyArrayObject *)PyArray_FROM_OTF(rho_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    vt_arr = (PyArrayObject *)PyArray_FROM_OTF(vt_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    if (height_obj != NULL && height_obj != Py_None)
        height_arr = (PyArrayObject *)PyArray_FROM_OTF(height_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    if (opflag_arr == NULL || depth_arr == NULL || temp_arr == NULL ||
        xne_arr == NULL || xna_arr == NULL || rho_arr == NULL || vt_arr == NULL ||
        (height_obj != NULL && height_obj != Py_None && height_arr == NULL))
        goto fail;

    if (PyArray_NDIM(opflag_arr) != 1 || PyArray_NDIM(depth_arr) != 1 ||
        PyArray_NDIM(temp_arr) != 1 || PyArray_NDIM(xne_arr) != 1 ||
        PyArray_NDIM(xna_arr) != 1 || PyArray_NDIM(rho_arr) != 1 ||
        PyArray_NDIM(vt_arr) != 1 ||
        (height_arr != NULL && PyArray_NDIM(height_arr) != 1))
    {
        PyErr_SetString(PyExc_ValueError, "InputModelEx arrays must be one-dimensional");
        goto fail;
    }
    if (PyArray_DIM(opflag_arr, 0) != 20)
    {
        PyErr_SetString(PyExc_ValueError, "Expected opflag array of size 20");
        goto fail;
    }
    depth_count = PyArray_DIM(depth_arr, 0);
    if (depth_count > 32767 ||
        PyArray_DIM(temp_arr, 0) != depth_count || PyArray_DIM(xne_arr, 0) != depth_count ||
        PyArray_DIM(xna_arr, 0) != depth_count || PyArray_DIM(rho_arr, 0) != depth_count ||
        PyArray_DIM(vt_arr, 0) != depth_count ||
        (height_arr != NULL && PyArray_DIM(height_arr, 0) != depth_count))
    {
        PyErr_SetString(PyExc_ValueError, "InputModelEx arrays must have the same depth");
        goto fail;
    }
    if (geometry == 1 && (height_arr == NULL || isnan(radius)))
    {
        PyErr_SetString(PyExc_ValueError, "SPH InputModelEx requires radius and height");
        goto fail;
    }
    if (geometry == 0 && height_arr != NULL)
    {
        PyErr_SetString(PyExc_ValueError, "PP InputModelEx requires height=None");
        goto fail;
    }

    nrhox = static_cast<short>(depth_count);
    args_c[0] = &nrhox;
    args_c[1] = &teff;
    args_c[2] = &grav;
    args_c[3] = &wlstd;
    args_c[4] = &geometry;
    args_c[5] = &depth_scale;
    args_c[6] = (short *)PyArray_DATA(opflag_arr);
    args_c[7] = (double *)PyArray_DATA(depth_arr);
    args_c[8] = (double *)PyArray_DATA(temp_arr);
    args_c[9] = (double *)PyArray_DATA(xne_arr);
    args_c[10] = (double *)PyArray_DATA(xna_arr);
    args_c[11] = (double *)PyArray_DATA(rho_arr);
    args_c[12] = (double *)PyArray_DATA(vt_arr);
    args_c[13] = &radius;
    args_c[14] = height_arr == NULL ? NULL : (double *)PyArray_DATA(height_arr);
    result = function(15, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        goto fail;
    }

    Py_XDECREF(opflag_arr);
    Py_XDECREF(depth_arr);
    Py_XDECREF(temp_arr);
    Py_XDECREF(xne_arr);
    Py_XDECREF(xna_arr);
    Py_XDECREF(rho_arr);
    Py_XDECREF(vt_arr);
    Py_XDECREF(height_arr);
    Py_RETURN_NONE;

fail:
    Py_XDECREF(opflag_arr);
    Py_XDECREF(depth_arr);
    Py_XDECREF(temp_arr);
    Py_XDECREF(xne_arr);
    Py_XDECREF(xna_arr);
    Py_XDECREF(rho_arr);
    Py_XDECREF(vt_arr);
    Py_XDECREF(height_arr);
    return NULL;
}

static char smelib_InputDepartureCoefficients_docstring[] = "Input Departure coefficients";
static PyObject *smelib_InputDepartureCoefficients(PyObject *self, PyObject *args)
{
    const int n = 2;
    void *args_c[n];
    const char *result = NULL;
    int linenumber;
    short nrhox;
    PyObject *bmatrix_obj = NULL;
    PyArrayObject *bmatrix_arr = NULL;

    if (!PyArg_ParseTuple(args, "Oi", &bmatrix_obj, &linenumber))
        return NULL;

    bmatrix_arr = (PyArrayObject *)PyArray_FROM_OTF(bmatrix_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);

    if (bmatrix_arr == NULL)
    {
        return NULL;
    }

    nrhox = GetNRHOX();

    if (PyArray_NDIM(bmatrix_arr) != 2)
    {
        Py_XDECREF(bmatrix_arr);
        PyErr_SetString(PyExc_ValueError, "Expected bmatrix with ndim == 2");
        return NULL;
    }
    if (PyArray_DIM(bmatrix_arr, 1) != 2)
    {
        Py_XDECREF(bmatrix_arr);
        PyErr_SetString(PyExc_ValueError, "Expected bmatrix with shape (nrhox, 2)");
        return NULL;
    }
    if (PyArray_DIM(bmatrix_arr, 0) != nrhox)
    {
        Py_XDECREF(bmatrix_arr);
        PyErr_SetString(PyExc_ValueError, "Expected bmatrix with shape (nrhox, 2)");
        return NULL;
    }

    args_c[0] = (double *)PyArray_DATA(bmatrix_arr);
    args_c[1] = &linenumber;
    result = InputDepartureCoefficients(n, args_c);

    Py_DECREF(bmatrix_arr);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    Py_RETURN_NONE;
}

static char smelib_GetDepartureCoefficients_docstring[] = "Get NLTE b's for specific line";
static PyObject *smelib_GetDepartureCoefficients(PyObject *self, PyObject *args)
{
    const int n = 3;
    void *args_c[n];
    const char *result = NULL;
    int nrhox, linenumber;

    PyArrayObject *bmatrix_arr;
    double *bmatrix_data;

    if (!PyArg_ParseTuple(args, "i", &linenumber))
        return NULL;

    nrhox = GetNRHOX();
    npy_intp dims[2] = {2, nrhox};
    bmatrix_arr = (PyArrayObject *)PyArray_SimpleNew(2, dims, NPY_DOUBLE);
    bmatrix_data = (double *)PyArray_DATA(bmatrix_arr);

    args_c[0] = bmatrix_data;
    args_c[1] = &nrhox;
    args_c[2] = &linenumber;
    result = GetDepartureCoefficients(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        Py_DecRef((PyObject *)bmatrix_arr);
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    return (PyObject *)bmatrix_arr;
}

static char smelib_ResetDepartureCoefficients_docstring[] = "Reset to LTE";
static PyObject *smelib_ResetDepartureCoefficients(PyObject *self, PyObject *args)
{
    const int n = 0;
    void **args_c = NULL;
    const char *result = NULL;

    result = ResetDepartureCoefficients(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }
    Py_RETURN_NONE;
}

static char smelib_InputAbund_docstring[] = "Read in abundances";
static PyObject *smelib_InputAbund(PyObject *self, PyObject *args)
{
    const int n = 1;
    void *args_c[n];
    const char *result = NULL;

    PyObject *abund_obj = NULL;
    PyArrayObject *abund_arr = NULL;

    if (!PyArg_ParseTuple(args, "O", &abund_obj))
        return NULL;

    abund_arr = (PyArrayObject *)PyArray_FROM_OTF(abund_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);

    if (abund_arr == NULL)
    {
        return NULL;
    }

    if (PyArray_NDIM(abund_arr) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected abundance array with ndim == 1");
        Py_XDECREF(abund_arr);
        return NULL;
    }

    if (PyArray_DIM(abund_arr, 0) != 99)
    {
        PyErr_SetString(PyExc_ValueError, "Expected abundance array with size 99");
        Py_XDECREF(abund_arr);
        return NULL;
    }

    args_c[0] = PyArray_DATA(abund_arr);
    result = InputAbund(n, args_c);

    Py_XDECREF(abund_arr);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }
    Py_RETURN_NONE;
}

static char smelib_Opacity_docstring[] = "Calculate opacities";
static PyObject *smelib_Opacity(PyObject *self, PyObject *args)
{
    const int n = 0;
    void **args_c = NULL;
    const char *result = NULL;

    result = Opacity(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }
    Py_RETURN_NONE;
}

static char smelib_GetOpacity_docstring[] = "Returns specific cont. opacity";
static PyObject *smelib_GetOpacity(PyObject *self, PyObject *args, PyObject *kwds)
{
    int n = 5;
    void *args_c[5];
    const char *result = NULL;
    char *choice = NULL, *species = NULL, *key = NULL;
    short number = -100;
    short length;
    IDL_STRING species_idl, key_idl;

    PyArrayObject *arr;

    static const char *keywords[] = {"flag", "species", "key", NULL};
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "s|ss", const_cast<char **>(keywords),
                                     &choice, &species, &key))
    {
        return NULL;
    }

    if (strcmp(choice, "COPSTD") == 0)
        number = -3;
    if (strcmp(choice, "COPRED") == 0)
        number = -2;
    if (strcmp(choice, "COPBLU") == 0)
        number = -1;
    if (strcmp(choice, "AHYD") == 0)
        number = 0;
    if (strcmp(choice, "AH2P") == 0)
        number = 1;
    if (strcmp(choice, "AHMIN") == 0)
        number = 2;
    if (strcmp(choice, "SIGH") == 0)
        number = 3;
    if (strcmp(choice, "AHE1") == 0)
        number = 4;
    if (strcmp(choice, "AHE2") == 0)
        number = 5;
    if (strcmp(choice, "AHEMIN") == 0)
        number = 6;
    if (strcmp(choice, "SIGHE") == 0)
        number = 7;
    if (strcmp(choice, "ACOOL") == 0)
        number = 8;
    if (strcmp(choice, "ALUKE") == 0)
        number = 9;
    if (strcmp(choice, "AHOT") == 0)
        number = 10;
    if (strcmp(choice, "SIGEL") == 0)
        number = 11;
    if (strcmp(choice, "SIGH2") == 0)
        number = 12;
    if (number == -100)
    {
        PyErr_SetString(PyExc_ValueError, "Unrecognized Opacity option");
        return NULL;
    }

    if (species != NULL)
    {
        species_idl.slen = strlen(species);
        species_idl.s = species;
        species_idl.stype = 0;
    }
    if (key != NULL)
    {
        key_idl.slen = strlen(key);
        key_idl.s = key;
        key_idl.stype = 0;
    }

    if (number == 8)
    {
        if (species == NULL || key == NULL)
        {
            PyErr_SetString(PyExc_ValueError, "Both species and key keywords need to be set for flag 'ACOOL'");
            return NULL;
        }
        n = 5;
        args_c[3] = &species_idl;
        args_c[4] = &key_idl;
    }
    else if (number == 9)
    {
        if (species == NULL)
        {
            PyErr_SetString(PyExc_ValueError, "Species needs to be set for flag 'ALUKE'");
            return NULL;
        }
        n = 4;
        args_c[3] = &species_idl;
    }
    else
    {
        n = 3;
    }

    length = GetNRHOX();
    npy_intp dims[] = {length};
    arr = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);

    args_c[0] = &number;
    args_c[1] = &length;
    args_c[2] = PyArray_DATA(arr);

    result = GetOpacity(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        Py_DECREF(arr);
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }
    return (PyObject *)arr;
}

static char smelib_GetContinuumOpacityComponents_docstring[] = "Returns continuum absorption, scattering, and total opacity";
static PyObject *smelib_GetContinuumOpacityComponents(PyObject *self, PyObject *args)
{
    const int n = 5;
    void *args_c[n];
    const char *result = NULL;
    npy_intp dims[1];
    short depth;
    double wave;
    PyObject *return_tuple = NULL;
    PyArrayObject *kappa = NULL, *sigma = NULL, *chi = NULL;

    if (!PyArg_ParseTuple(args, "d", &wave))
        return NULL;

    depth = GetNRHOX();
    dims[0] = depth;
    kappa = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);
    sigma = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);
    chi = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);
    if (kappa == NULL || sigma == NULL || chi == NULL)
        goto fail;

    args_c[0] = &wave;
    args_c[1] = &depth;
    args_c[2] = PyArray_DATA(kappa);
    args_c[3] = PyArray_DATA(sigma);
    args_c[4] = PyArray_DATA(chi);
    result = GetContinuumOpacityComponents(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        goto fail;
    }

    return_tuple = PyTuple_New(3);
    if (return_tuple == NULL)
        goto fail;
    PyTuple_SET_ITEM(return_tuple, 0, (PyObject *)kappa);
    kappa = NULL;
    PyTuple_SET_ITEM(return_tuple, 1, (PyObject *)sigma);
    sigma = NULL;
    PyTuple_SET_ITEM(return_tuple, 2, (PyObject *)chi);
    chi = NULL;
    return return_tuple;

fail:
    Py_XDECREF(kappa);
    Py_XDECREF(sigma);
    Py_XDECREF(chi);
    return NULL;
}

static char smelib_GetContinuumScatteringSource_docstring[] = "Returns continuum scattering mean intensity and source for the current geometry";
static PyObject *smelib_GetContinuumScatteringSource(PyObject *self, PyObject *args)
{
    const int n = 4;
    void *args_c[n];
    const char *result = NULL;
    npy_intp dims[1];
    short depth;
    double wave;
    PyObject *return_tuple = NULL;
    PyArrayObject *jbar = NULL, *source = NULL;

    if (!PyArg_ParseTuple(args, "d", &wave))
        return NULL;

    depth = GetNRHOX();
    dims[0] = depth;
    jbar = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);
    source = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);
    if (jbar == NULL || source == NULL)
        goto fail;

    args_c[0] = &wave;
    args_c[1] = &depth;
    args_c[2] = PyArray_DATA(jbar);
    args_c[3] = PyArray_DATA(source);
    result = GetContinuumScatteringSource(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        goto fail;
    }

    return_tuple = PyTuple_New(2);
    if (return_tuple == NULL)
        goto fail;
    PyTuple_SET_ITEM(return_tuple, 0, (PyObject *)jbar);
    jbar = NULL;
    PyTuple_SET_ITEM(return_tuple, 1, (PyObject *)source);
    source = NULL;
    return return_tuple;

fail:
    Py_XDECREF(jbar);
    Py_XDECREF(source);
    return NULL;
}

static char smelib_GetFraction_docstring[] = "Returns fraction/partition function for a species";
static PyObject *smelib_GetFraction(PyObject *self, PyObject *args, PyObject *kwds)
{
    int n = 4;
    void *args_c[4];
    const char *result = NULL;
    char *species = NULL;
    short mode = 2;
    short length;
    IDL_STRING species_idl;

    PyArrayObject *arr;

    static const char *keywords[] = {"species", "mode", NULL};
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "s|h", const_cast<char **>(keywords),
                                     &species, &mode))
        return NULL;

    species_idl.slen = strlen(species);
    species_idl.s = species;
    species_idl.stype = 0;

    length = GetNRHOX();
    npy_intp dims[] = {length};
    arr = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);

    args_c[0] = &species_idl;
    args_c[1] = &mode;
    args_c[2] = &length;
    args_c[3] = PyArray_DATA(arr);

    result = GetFraction(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        Py_DECREF(arr);
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }
    return (PyObject *)arr;
}

static char smelib_Ionization_docstring[] = "Perform EOS calculations";
static PyObject *smelib_Ionization(PyObject *self, PyObject *args)
{
    const int n = 1;
    void *args_c[n];
    const char *result = NULL;
    short flag = 0;

    if (!PyArg_ParseTuple(args, "h", &flag))
        return NULL;

    args_c[0] = &flag;
    result = Ionization(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_WarnEx(PyExc_Warning, result, 2);
    }
    Py_RETURN_NONE;
}

static char smelib_GetDensity_docstring[] = "Returns density in g/cm^3";
static PyObject *smelib_GetDensity(PyObject *self, PyObject *args)
{
    const int n = 2;
    void *args_c[n];
    const char *result = NULL;

    short length = 0;
    PyArrayObject *arr = NULL;

    length = GetNRHOX();
    npy_intp dims[] = {length};
    arr = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);

    args_c[0] = &length;
    args_c[1] = PyArray_DATA(arr);
    result = GetDensity(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        Py_DECREF(arr);
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }
    return (PyObject *)arr;
}

static char smelib_GetNatom_docstring[] = "Returns atomic number density";
static PyObject *smelib_GetNatom(PyObject *self, PyObject *args)
{
    const int n = 2;
    void *args_c[n];
    const char *result = NULL;

    short length = 0;
    PyArrayObject *arr = NULL;

    length = GetNRHOX();
    npy_intp dims[] = {length};
    arr = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);

    args_c[0] = &length;
    args_c[1] = PyArray_DATA(arr);
    result = GetNatom(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        Py_DECREF(arr);
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }
    return (PyObject *)arr;
}

static char smelib_GetNelec_docstring[] = "Returns electron number density";
static PyObject *smelib_GetNelec(PyObject *self, PyObject *args)
{
    const int n = 2;
    void *args_c[n];
    const char *result = NULL;

    short length = 0;
    PyArrayObject *arr = NULL;

    length = GetNRHOX();
    npy_intp dims[] = {length};
    arr = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);

    args_c[0] = &length;
    args_c[1] = PyArray_DATA(arr);
    result = GetNelec(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        Py_DECREF(arr);
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }
    return (PyObject *)arr;
}

static char smelib_Transf_docstring[] = "Computes spectral synthesis";
static PyObject *smelib_Transf(PyObject *self, PyObject *args, PyObject *kwds)
{
    const int n = 12;
    void *args_c[n];
    const char *result = NULL;

    short nmu, keep_lineop = 1, long_continuum = 1;
    int nwmax = 40000, nw = 0;
    double accrt = 1e-4, accwi = 3e-3;
    npy_intp dims[1];
    npy_intp dims2[2];

    PyObject *mu_obj = NULL, *wave_obj = NULL;
    PyObject *return_tuple = NULL, *nw_obj = NULL;

    PyArrayObject *mu_arr = NULL, *cint_arr = NULL, *cintr_arr = NULL;
    PyArrayObject *wave_arr = NULL, *sint_arr = NULL;

    static const char *keywords[] = {"mu", "wave", "nwmax", "accrt", "accwi", "keep_lineop", "long_continuum", NULL};
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "O|Oiddhh", const_cast<char **>(keywords),
                                     &mu_obj, &wave_obj, &nwmax, &accrt, &accwi, &keep_lineop, &long_continuum))
        return NULL;

    mu_arr = (PyArrayObject *)PyArray_FROM_OTF(mu_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    if (mu_arr == NULL)
        goto fail;

    if (PyArray_NDIM(mu_arr) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected mu array of ndim == 1");
        goto fail;
    }

    if (wave_obj != NULL && wave_obj != Py_None)
    {
        // Reuse wavelength grid
        wave_arr = (PyArrayObject *)PyArray_FROM_OTF(wave_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
        if (wave_arr == NULL)
            goto fail;

        if (PyArray_NDIM(wave_arr) != 1)
        {
            PyErr_SetString(PyExc_ValueError, "Expected wavelength array of ndim == 1");
            goto fail;
        }

        nw = PyArray_DIM(wave_arr, 0);
        nwmax = nw;
    }
    else
    {
        // Create a new wavelength grid
        nw = 0;
        dims[0] = nwmax;
        wave_arr = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);
        if (wave_arr == NULL)
            goto fail;
    }

    nmu = PyArray_DIM(mu_arr, 0);

    dims[0] = nmu;
    cintr_arr = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);
    if (cintr_arr == NULL)
        goto fail;

    dims2[0] = nwmax;
    dims2[1] = nmu;
    cint_arr = (PyArrayObject *)PyArray_SimpleNew(2, dims2, NPY_DOUBLE);
    sint_arr = (PyArrayObject *)PyArray_SimpleNew(2, dims2, NPY_DOUBLE);
    if (cint_arr == NULL || sint_arr == NULL)
        goto fail;

    args_c[0] = &nmu;
    args_c[1] = PyArray_DATA(mu_arr);
    args_c[2] = PyArray_DATA(cint_arr);
    args_c[3] = PyArray_DATA(cintr_arr);
    args_c[4] = &nwmax;
    args_c[5] = &nw;
    args_c[6] = PyArray_DATA(wave_arr);
    args_c[7] = PyArray_DATA(sint_arr);
    args_c[8] = &accrt;
    args_c[9] = &accwi;
    args_c[10] = &keep_lineop;
    args_c[11] = &long_continuum;

    result = Transf(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        goto fail;
    }

    Py_DECREF(cintr_arr);
    cintr_arr = NULL;

    return_tuple = PyTuple_New(4);
    if (return_tuple == NULL)
        goto fail;

    nw_obj = PyLong_FromLong((long)nw);
    if (nw_obj == NULL)
        goto fail;

    PyTuple_SET_ITEM(return_tuple, 0, nw_obj);
    nw_obj = NULL;

    PyTuple_SET_ITEM(return_tuple, 1, (PyObject *)wave_arr);
    wave_arr = NULL;
    PyTuple_SET_ITEM(return_tuple, 2, (PyObject *)sint_arr);
    sint_arr = NULL;
    PyTuple_SET_ITEM(return_tuple, 3, (PyObject *)cint_arr);
    cint_arr = NULL;

    Py_DECREF(mu_arr);
    mu_arr = NULL;

    return return_tuple;

fail:
    Py_XDECREF(mu_arr);
    Py_XDECREF(wave_arr);
    Py_XDECREF(cint_arr);
    Py_XDECREF(cintr_arr);
    Py_XDECREF(sint_arr);
    Py_XDECREF(nw_obj);
    Py_XDECREF(return_tuple);
    return NULL;
}

static char smelib_CentralDepth_docstring[] = "Computes line central depths";
static PyObject *smelib_CentralDepth(PyObject *self, PyObject *args, PyObject *kwds)
{
    const int n = 5;
    void *args_c[n];
    const char *result = NULL;
    npy_intp dims[1];

    int nmu, nwsize;
    double accrt = 1e-4;
    PyObject *mu_obj = NULL;
    PyArrayObject *mu_arr = NULL, *table_arr = NULL;

    static const char *keywords[] = {"mu", "accrt", NULL};
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "O|d", const_cast<char **>(keywords),
                                     &mu_obj, &accrt))
        return NULL;

    mu_arr = (PyArrayObject *)PyArray_FROM_OTF(mu_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    if (mu_arr == NULL)
        goto fail;

    if (PyArray_NDIM(mu_arr) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected mu array with ndim == 1");
        goto fail;
    }

    nmu = PyArray_DIM(mu_arr, 0);
    nwsize = GetNLINES();

    dims[0] = nwsize;
    table_arr = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_FLOAT);
    if (table_arr == NULL)
        goto fail;

    args_c[0] = &nmu;
    args_c[1] = PyArray_DATA(mu_arr);
    args_c[2] = &nwsize;
    args_c[3] = PyArray_DATA(table_arr);
    args_c[4] = &accrt;
    result = CentralDepth(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        goto fail;
    }

    Py_DECREF(mu_arr);
    mu_arr = NULL;
    return (PyObject *)table_arr;

fail:
    Py_XDECREF(mu_arr);
    Py_XDECREF(table_arr);
    return NULL;
}

static char smelib_ALMAXRange_docstring[] = "Compute first-stage ALMAX and line range";
static PyObject *smelib_ALMAXRange(PyObject *self, PyObject *args, PyObject *kwds)
{
    const int n = 4;
    void *args_c[n];
    const char *result = NULL;
    npy_intp dims_almax[1], dims_range[2];
    int n_lines;
    double accrt = 1e-4;
    PyObject *ret_tuple = NULL;
    PyArrayObject *almax_arr = NULL, *range_arr = NULL;

    static const char *keywords[] = {"accrt", NULL};
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "|d", const_cast<char **>(keywords), &accrt))
        return NULL;

    n_lines = GetNLINES();
    dims_almax[0] = n_lines;
    dims_range[0] = n_lines;
    dims_range[1] = 2;

    almax_arr = (PyArrayObject *)PyArray_SimpleNew(1, dims_almax, NPY_DOUBLE);
    range_arr = (PyArrayObject *)PyArray_SimpleNew(2, dims_range, NPY_DOUBLE);
    if (almax_arr == NULL || range_arr == NULL)
        goto fail;

    args_c[0] = PyArray_DATA(almax_arr);
    args_c[1] = PyArray_DATA(range_arr);
    args_c[2] = &n_lines;
    args_c[3] = &accrt;
    result = ALMAXRange(n, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        goto fail;
    }

    ret_tuple = PyTuple_New(2);
    if (ret_tuple == NULL)
        goto fail;

    PyTuple_SET_ITEM(ret_tuple, 0, (PyObject *)almax_arr);
    almax_arr = NULL;
    PyTuple_SET_ITEM(ret_tuple, 1, (PyObject *)range_arr);
    range_arr = NULL;
    return ret_tuple;

fail:
    Py_XDECREF(almax_arr);
    Py_XDECREF(range_arr);
    Py_XDECREF(ret_tuple);
    return NULL;
}

static char smelib_GetLineOpacity_docstring[] = "Returns specific line opacity";
static PyObject *smelib_GetLineOpacity(PyObject *self, PyObject *args)
{
    const int n = 7;
    void *args_c[n];
    const char *result = NULL;
    npy_intp dims[1];
    short depth;
    double wave;
    PyObject *return_tuple = NULL;
    PyArrayObject *lop = NULL, *cop = NULL, *scr = NULL, *tsf = NULL, *csf = NULL;

    if (!PyArg_ParseTuple(args, "d", &wave))
        return NULL;

    depth = GetNRHOX();
    dims[0] = depth;
    lop = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);
    cop = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);
    scr = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);
    tsf = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);
    csf = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_DOUBLE);
    if (lop == NULL || cop == NULL || scr == NULL || tsf == NULL || csf == NULL)
        goto fail;

    // wave, nmu, lop, cop, scr, tsf, csf,
    args_c[0] = &wave;
    args_c[1] = &depth;
    args_c[2] = PyArray_DATA(lop);
    args_c[3] = PyArray_DATA(cop);
    args_c[4] = PyArray_DATA(scr);
    args_c[5] = PyArray_DATA(tsf);
    args_c[6] = PyArray_DATA(csf);
    result = GetLineOpacity(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        goto fail;
    }

    return_tuple = PyTuple_New(5);
    if (return_tuple == NULL)
        goto fail;

    PyTuple_SET_ITEM(return_tuple, 0, (PyObject *)lop);
    lop = NULL;
    PyTuple_SET_ITEM(return_tuple, 1, (PyObject *)cop);
    cop = NULL;
    PyTuple_SET_ITEM(return_tuple, 2, (PyObject *)scr);
    scr = NULL;
    PyTuple_SET_ITEM(return_tuple, 3, (PyObject *)tsf);
    tsf = NULL;
    PyTuple_SET_ITEM(return_tuple, 4, (PyObject *)csf);
    csf = NULL;

    return return_tuple;

fail:
    Py_XDECREF(lop);
    Py_XDECREF(cop);
    Py_XDECREF(scr);
    Py_XDECREF(tsf);
    Py_XDECREF(csf);
    Py_XDECREF(return_tuple);
    return NULL;
}

static char smelib_GetLineRange_docstring[] = "Get validity range for every line";
static PyObject *smelib_GetLineRange(PyObject *self, PyObject *args)
{
    const int n = 2;
    void *args_c[n];
    const char *result = NULL;
    npy_intp dims[2];
    int n_lines;

    PyArrayObject *arr = NULL;

    n_lines = GetNLINES();
    dims[0] = n_lines;
    dims[1] = 2;
    arr = (PyArrayObject *)PyArray_SimpleNew(2, dims, NPY_DOUBLE);

    args_c[0] = PyArray_DATA(arr);
    args_c[1] = &n_lines;
    result = GetLineRange(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        Py_DECREF(arr);
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    return (PyObject *)arr;
}

static char smelib_GetNLTEflags_docstring[] = "Get line list NLTE flags";
static PyObject *smelib_GetNLTEflags(PyObject *self, PyObject *args)
{
    const int n = 2;
    void *args_c[n];
    const char *result = NULL;
    npy_intp dims[2];
    int n_lines;

    PyArrayObject *arr = NULL;

    n_lines = GetNLINES();
    dims[0] = n_lines;
    arr = (PyArrayObject *)PyArray_SimpleNew(1, dims, NPY_SHORT);

    args_c[0] = PyArray_DATA(arr);
    args_c[1] = &n_lines;
    result = GetNLTEflags(n, args_c);

    if (result != NULL && result[0] != OK_response)
    {
        Py_DECREF(arr);
        PyErr_SetString(PyExc_RuntimeError, result);
        return NULL;
    }

    return (PyObject *)arr;
}

// Use the same library as InputModel, including on Windows where the Python
// extension does not re-export symbols from its dependencies.
using PhysicalPath = int (*)(int, double*, double*, double*, double*, double*,
                             double*, int, int, double*, double*);
using PhysicalState = int (*)(int, double*, int, double*, int, int, double*, double*);

static PhysicalPath physical_path()
{
    return reinterpret_cast<PhysicalPath>(lookup_optional_smelib_symbol("SMEPhysicalCFLDPath"));
}

static PhysicalState physical_state()
{
    return reinterpret_cast<PhysicalState>(lookup_optional_smelib_symbol("SMEPhysicalCFLD"));
}

static PyObject *has_physical_cfld(PyObject *, PyObject *)
{
    return PyBool_FromLong(physical_path() && physical_state());
}

// Allocate both outputs here so even direct callers cannot pass short buffers.
static PyObject *physical_cfld(PyObject *args, bool path)
{
    PyArrayObject *a[6];
    int option, ng;
    if (path) {
        if (!PyArg_ParseTuple(args, "O!O!O!O!O!O!ii",
                              &PyArray_Type, &a[0], &PyArray_Type, &a[1],
                              &PyArray_Type, &a[2], &PyArray_Type, &a[3],
                              &PyArray_Type, &a[4], &PyArray_Type, &a[5], &option, &ng))
            return NULL;
    } else if (!PyArg_ParseTuple(args, "O!O!ii", &PyArray_Type, &a[0],
                                 &PyArray_Type, &a[1], &option, &ng))
        return NULL;

    double *data[6];
    for (int i = 0; i < (path ? 6 : 2); ++i) {
        if (PyArray_NDIM(a[i]) != 1 || PyArray_TYPE(a[i]) != NPY_DOUBLE ||
            !PyArray_ISCARRAY_RO(a[i]) || !PyArray_ISNOTSWAPPED(a[i]) ||
            PyArray_SIZE(a[i]) < 1 || PyArray_SIZE(a[i]) > INT_MAX ||
            (path && PyArray_SIZE(a[i]) != PyArray_SIZE(a[0]))) {
            PyErr_SetString(PyExc_ValueError, "Expected contiguous native double vectors with compatible lengths");
            return NULL;
        }
        data[i] = static_cast<double *>(PyArray_DATA(a[i]));
    }
    int n = static_cast<int>(PyArray_SIZE(a[0]));
    int rays = static_cast<int>(PyArray_SIZE(a[1]));
    int layers = path ? n : option;
    if (layers < 3 || layers > INT_MAX / 6 || (path && option != 0 && option != 1)) {
        PyErr_SetString(PyExc_ValueError, "Invalid CFLD layer count or tangent flag");
        return NULL;
    }
    auto solve_path = physical_path();
    auto solve_state = physical_state();
    if (!solve_path || !solve_state) {
        PyErr_SetString(PyExc_RuntimeError, "Loaded SMElib lacks the optional physical CFLD extension");
        return NULL;
    }
    npy_intp dims[] = {n, rays, 6, layers - 1};
    npy_intp info[] = {n, rays, path ? 7 : 9};
    int start = path ? 2 : 0;
    PyObject *channels = PyArray_ZEROS(4 - start, dims + start, NPY_DOUBLE, 0);
    if (!channels) return NULL;
    PyObject *metadata = PyArray_ZEROS(3 - start, info + start, NPY_DOUBLE, 0);
    if (!metadata) {
        Py_DECREF(channels);
        return NULL;
    }
    double *out = static_cast<double *>(PyArray_DATA(reinterpret_cast<PyArrayObject *>(channels)));
    double *meta = static_cast<double *>(PyArray_DATA(reinterpret_cast<PyArrayObject *>(metadata)));
    int rc = path ? solve_path(n, data[0], data[1], data[2], data[3], data[4], data[5],
                               option, ng, out, meta)
                  : solve_state(n, data[0], rays, data[1], layers, ng, out, meta);
    return Py_BuildValue("iNN", rc, channels, metadata);
}

static PyObject *smelib_PhysicalCFLD(PyObject *, PyObject *args)
{
    return physical_cfld(args, false);
}

static PyObject *smelib_PhysicalCFLDPath(PyObject *, PyObject *args)
{
    return physical_cfld(args, true);
}

static char smelib_ContributionFunctions_docstring[] = "Compute contribution functions.";
static PyObject *smelib_ContributionFunctions(PyObject *self, PyObject *args, PyObject *kwds)
{
    const int n = 8;
    void *args_c[n];
    const char *result = NULL;

    short nmu, keep_lineop = 1, long_continuum = 1;
    double accrt = 1e-4, accwi = 3e-3;
    int nw = 0, nrhox = GetNRHOX(), nwmax = 40000;
    npy_intp dims3[3];

    PyObject *mu_obj = NULL, *wave_obj = NULL;
    PyArrayObject *mu_arr = NULL;
    PyArrayObject *wave_arr = NULL;
    PyArrayObject *table_arr = NULL, *ctable_arr = NULL;
    PyObject *ret_tuple = NULL;

    static const char *keywords[] = {"mu", "wave", "nwmax", "accrt", "accwi", "keep_lineop", "long_continuum", NULL};
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "O|Oiddhh", const_cast<char **>(keywords),
                                     &mu_obj, &wave_obj, &nwmax, &accrt, &accwi, &keep_lineop, &long_continuum))
        return NULL;

    mu_arr = (PyArrayObject *)PyArray_FROM_OTF(mu_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    if (mu_arr == NULL)
        goto fail;

    if (PyArray_NDIM(mu_arr) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected mu array of ndim == 1");
        goto fail;
    }
    nmu = PyArray_DIM(mu_arr, 0);

    if (wave_obj == NULL || wave_obj == Py_None)
    {
        PyErr_SetString(PyExc_ValueError, "ContributionFunctions requires an explicit wavelength grid");
        goto fail;
    }

    wave_arr = (PyArrayObject *)PyArray_FROM_OTF(wave_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    if (wave_arr == NULL)
        goto fail;

    if (PyArray_NDIM(wave_arr) != 1)
    {
        PyErr_SetString(PyExc_ValueError, "Expected wavelength array of ndim == 1");
        goto fail;
    }

    nw = PyArray_DIM(wave_arr, 0);
    nwmax = nw;

    dims3[0] = nwmax;
    dims3[1] = nmu;
    dims3[2] = nrhox;
    table_arr = (PyArrayObject *)PyArray_SimpleNew(3, dims3, NPY_DOUBLE);
    ctable_arr = (PyArrayObject *)PyArray_SimpleNew(3, dims3, NPY_DOUBLE);
    if (table_arr == NULL || ctable_arr == NULL)
        goto fail;

    args_c[0] = &nmu;
    args_c[1] = PyArray_DATA(mu_arr);
    args_c[2] = &nw;
    args_c[3] = &nw;
    args_c[4] = PyArray_DATA(wave_arr);
    args_c[5] = PyArray_DATA(table_arr);
    args_c[6] = PyArray_DATA(ctable_arr);
    args_c[7] = &long_continuum;

    result = Contribution_functions(n, args_c);
    if (result != NULL && result[0] != OK_response)
    {
        PyErr_SetString(PyExc_RuntimeError, result);
        goto fail;
    }

    ret_tuple = PyTuple_New(2);
    if (ret_tuple == NULL)
        goto fail;

    PyTuple_SET_ITEM(ret_tuple, 0, (PyObject *)table_arr);
    table_arr = NULL;
    PyTuple_SET_ITEM(ret_tuple, 1, (PyObject *)ctable_arr);
    ctable_arr = NULL;

    Py_DECREF(mu_arr);
    mu_arr = NULL;
    Py_DECREF(wave_arr);
    wave_arr = NULL;

    return ret_tuple;

fail:
    Py_XDECREF(mu_arr);
    Py_XDECREF(wave_arr);
    Py_XDECREF(table_arr);
    Py_XDECREF(ctable_arr);
    Py_XDECREF(ret_tuple);
    return NULL;
}

static PyMethodDef module_methods[] = {
    {"LibraryVersion", smelib_LibraryVersion, METH_NOARGS, smelib_LibraryVersion_docstring},
    {"GetDataFiles", smelib_GetDataFiles, METH_NOARGS, smelib_GetDataFiles_docstring},
    {"GetLibraryPath", smelib_GetLibraryPath, METH_NOARGS, smelib_GetLibraryPath_docstring},
    {"SetLibraryPath", smelib_SetLibraryPath, METH_VARARGS, smelib_SetLibraryPath_docstring},
    {"SetHlinopWarningMode", smelib_SetHlinopWarningMode, METH_VARARGS, smelib_SetHlinopWarningMode_docstring},
    {"SetHydrogenProfileMode", smelib_SetHydrogenProfileMode, METH_VARARGS, smelib_SetHydrogenProfileMode_docstring},
    {"GetHydrogenProfileMode", smelib_GetHydrogenProfileMode, METH_NOARGS, smelib_GetHydrogenProfileMode_docstring},
    {"SetHydrogenOccupation", smelib_SetHydrogenOccupation, METH_VARARGS, smelib_SetHydrogenOccupation_docstring},
    {"GetHydrogenOccupationMode", smelib_GetHydrogenOccupationMode, METH_NOARGS, smelib_GetHydrogenOccupationMode_docstring},
    {"SetHydrogenTB09", smelib_SetHydrogenTB09, METH_VARARGS, smelib_SetHydrogenTB09_docstring},
    {"GetHydrogenTB09Mode", smelib_GetHydrogenTB09Mode, METH_NOARGS, smelib_GetHydrogenTB09Mode_docstring},
    {"SetWavelengthMedium", smelib_SetWavelengthMedium, METH_VARARGS, smelib_SetWavelengthMedium_docstring},
    {"GetWavelengthMedium", smelib_GetWavelengthMedium, METH_NOARGS, smelib_GetWavelengthMedium_docstring},
    {"GetHlinopWarnings", smelib_GetHlinopWarnings, METH_NOARGS, smelib_GetHlinopWarnings_docstring},
    {"InputWaveRange", smelib_InputWaveRange, METH_VARARGS, smelib_InputWaveRange_docstring},
    {"SetVWscale", smelib_SetVWscale, METH_VARARGS, smelib_SetVWscale_docstring},
    {"SetH2broad", smelib_SetH2broad, METH_NOARGS, smelib_SetH2broad_docstring},
    {"ClearH2broad", smelib_ClearH2broad, METH_NOARGS, smelib_ClearH2broad_docstring},
    {"SetLineInfoMode", smelib_SetLineInfoMode, METH_VARARGS, smelib_SetLineInfoMode_docstring},
    {"SetAdaptiveTransferGridMode", smelib_SetAdaptiveTransferGridMode, METH_VARARGS, smelib_SetAdaptiveTransferGridMode_docstring},
    {"SelectStrongLinesByBins", smelib_SelectStrongLinesByBins, METH_VARARGS, smelib_SelectStrongLinesByBins_docstring},
    {"SetContinuumScatteringSourceMode", smelib_SetContinuumScatteringSourceMode, METH_VARARGS, smelib_SetContinuumScatteringSourceMode_docstring},
    {"GetContinuumScatteringCapabilities", smelib_GetContinuumScatteringCapabilities, METH_NOARGS, smelib_GetContinuumScatteringCapabilities_docstring},
    {"SetContinuumOpacityGrid", smelib_SetContinuumOpacityGrid, METH_VARARGS, smelib_SetContinuumOpacityGrid_docstring},
    {"GetContinuumOpacityGridStats", smelib_GetContinuumOpacityGridStats, METH_NOARGS, smelib_GetContinuumOpacityGridStats_docstring},
    {"SetEosWarmStartMode", smelib_SetEosWarmStartMode, METH_VARARGS, smelib_SetEosWarmStartMode_docstring},
    {"InputLinePrecomputedInfo", smelib_InputLinePrecomputedInfo, METH_VARARGS, smelib_InputLinePrecomputedInfo_docstring},
    {"InputLineList", smelib_InputLineList, METH_VARARGS, smelib_InputLineList_docstring},
    {"OutputLineList", smelib_OutputLineList, METH_NOARGS, smelib_OutputLineList_docstring},
    {"UpdateLineList", smelib_UpdateLineList, METH_VARARGS, smelib_UpdateLineList_docstring},
    {"InputModel", (PyCFunction)(void (*)(void))smelib_InputModel, METH_VARARGS | METH_KEYWORDS, smelib_InputModel_docstring},
    {"GetModelInputCapabilities", smelib_GetModelInputCapabilities, METH_NOARGS, smelib_GetModelInputCapabilities_docstring},
    {"InputModelEx", (PyCFunction)(void (*)(void))smelib_InputModelEx, METH_VARARGS | METH_KEYWORDS, smelib_InputModelEx_docstring},
    {"InputDepartureCoefficients", smelib_InputDepartureCoefficients, METH_VARARGS, smelib_InputDepartureCoefficients_docstring},
    {"GetDepartureCoefficients", smelib_GetDepartureCoefficients, METH_VARARGS, smelib_GetDepartureCoefficients_docstring},
    {"ResetDepartureCoefficients", smelib_ResetDepartureCoefficients, METH_NOARGS, smelib_ResetDepartureCoefficients_docstring},
    {"InputAbund", smelib_InputAbund, METH_VARARGS, smelib_InputAbund_docstring},
    {"Opacity", smelib_Opacity, METH_NOARGS, smelib_Opacity_docstring},
    {"GetOpacity", (PyCFunction)(void (*)(void))smelib_GetOpacity, METH_VARARGS | METH_KEYWORDS, smelib_GetOpacity_docstring},
    {"GetContinuumOpacityComponents", smelib_GetContinuumOpacityComponents, METH_VARARGS, smelib_GetContinuumOpacityComponents_docstring},
    {"GetContinuumScatteringSource", smelib_GetContinuumScatteringSource, METH_VARARGS, smelib_GetContinuumScatteringSource_docstring},
    {"GetFraction", (PyCFunction)(void (*)(void))smelib_GetFraction, METH_VARARGS | METH_KEYWORDS, smelib_GetFraction_docstring},
    {"Ionization", smelib_Ionization, METH_VARARGS, smelib_Ionization_docstring},
    {"GetDensity", smelib_GetDensity, METH_NOARGS, smelib_GetDensity_docstring},
    {"GetNatom", smelib_GetNatom, METH_NOARGS, smelib_GetNatom_docstring},
    {"GetNelec", smelib_GetNelec, METH_NOARGS, smelib_GetNelec_docstring},
    {"Transf", (PyCFunction)(void (*)(void))smelib_Transf, METH_VARARGS | METH_KEYWORDS, smelib_Transf_docstring},
    {"CentralDepth", (PyCFunction)(void (*)(void))smelib_CentralDepth, METH_VARARGS | METH_KEYWORDS, smelib_CentralDepth_docstring},
    {"ALMAXRange", (PyCFunction)(void (*)(void))smelib_ALMAXRange, METH_VARARGS | METH_KEYWORDS, smelib_ALMAXRange_docstring},
    {"GetLineOpacity", smelib_GetLineOpacity, METH_VARARGS, smelib_GetLineOpacity_docstring},
    {"GetLineRange", smelib_GetLineRange, METH_NOARGS, smelib_GetLineRange_docstring},
    {"GetNLTEflags", smelib_GetNLTEflags, METH_NOARGS, smelib_GetNLTEflags_docstring},
    {"_HasPhysicalCFLD", has_physical_cfld, METH_NOARGS, NULL},
    {"_SMEPhysicalCFLD", smelib_PhysicalCFLD, METH_VARARGS, NULL},
    {"_SMEPhysicalCFLDPath", smelib_PhysicalCFLDPath, METH_VARARGS, NULL},
    {"ContributionFunctions", (PyCFunction)smelib_ContributionFunctions, METH_VARARGS | METH_KEYWORDS, smelib_ContributionFunctions_docstring},
    {NULL, NULL, 0, NULL}};

PyMODINIT_FUNC PyInit__smelib(void)
{
    static struct PyModuleDef smelibmodule = {
        PyModuleDef_HEAD_INIT,
        "smelib",         /* name of module */
        module_docstring, /* module documentation, may be NULL */
        -1,               /* size of per-interpreter state of the module,
                          or -1 if the module keeps state in global variables. */
        module_methods};

    PyObject *m = PyModule_Create(&smelibmodule);
    if (m == NULL)
        return NULL;

    /* Load `numpy` functionality. */
    import_array();

    return m;
}
