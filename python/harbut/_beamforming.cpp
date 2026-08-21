#define PY_SSIZE_T_CLEAN
#define NPY_NO_DEPRECATED_API NPY_1_7_API_VERSION

#include <Python.h>
#include <numpy/arrayobject.h>
#include <numpy/npy_math.h>

#include "beamformingCore.h"

#include <cmath>
#include <complex>
#include <exception>
#include <string>
#include <vector>

namespace {

using Complex = std::complex<float>;

class ArrayHandle {
public:
    explicit ArrayHandle(PyArrayObject* array = nullptr) : array_(array) {}
    ~ArrayHandle() { Py_XDECREF(reinterpret_cast<PyObject*>(array_)); }
    ArrayHandle(const ArrayHandle&) = delete;
    ArrayHandle& operator=(const ArrayHandle&) = delete;

    PyArrayObject* get() const { return array_; }
    PyArrayObject* release() {
        PyArrayObject* result = array_;
        array_ = nullptr;
        return result;
    }

private:
    PyArrayObject* array_;
};

ArrayHandle asArray(PyObject* value, int type, int dimensions, const char* name) {
    auto* array = reinterpret_cast<PyArrayObject*>(
        PyArray_FROM_OTF(value, type, NPY_ARRAY_IN_ARRAY));
    if (!array) {
        return ArrayHandle();
    }
    if (PyArray_NDIM(array) != dimensions) {
        PyErr_Format(PyExc_ValueError, "%s must have %d dimensions", name, dimensions);
        Py_DECREF(reinterpret_cast<PyObject*>(array));
        return ArrayHandle();
    }
    return ArrayHandle(array);
}

bool readPoints(PyObject* value, const char* name,
                std::vector<float>& x, std::vector<float>& y) {
    ArrayHandle array = asArray(value, NPY_DOUBLE, 2, name);
    if (!array.get()) {
        return false;
    }
    if (PyArray_DIM(array.get(), 1) != 2 || PyArray_DIM(array.get(), 0) <= 0) {
        PyErr_Format(PyExc_ValueError,
                     "%s must have shape (n, 2) with n > 0", name);
        return false;
    }

    const npy_intp n = PyArray_DIM(array.get(), 0);
    const double* data = static_cast<const double*>(PyArray_DATA(array.get()));
    x.resize(static_cast<std::size_t>(n));
    y.resize(static_cast<std::size_t>(n));
    for (npy_intp i = 0; i < n; ++i) {
        const double px = data[2*i];
        const double py = data[2*i + 1];
        if (!std::isfinite(px) || !std::isfinite(py)) {
            PyErr_Format(PyExc_ValueError, "%s must contain finite coordinates", name);
            return false;
        }
        x[static_cast<std::size_t>(i)] = static_cast<float>(px);
        y[static_cast<std::size_t>(i)] = static_cast<float>(py);
    }
    return true;
}

bool readKMatrix(PyObject* value, int nRec, int nSrc,
                 std::vector<Complex>& output) {
    ArrayHandle array = asArray(value, NPY_CDOUBLE, 2, "k_mat");
    if (!array.get()) {
        return false;
    }
    if (PyArray_DIM(array.get(), 0) != nRec || PyArray_DIM(array.get(), 1) != nSrc) {
        PyErr_SetString(PyExc_ValueError,
                        "k_mat must have shape (n_receivers, n_sources)");
        return false;
    }

    const auto* data = static_cast<const npy_cdouble*>(PyArray_DATA(array.get()));
    output.resize(static_cast<std::size_t>(nRec) * static_cast<std::size_t>(nSrc));
    for (int r = 0; r < nRec; ++r) {
        for (int s = 0; s < nSrc; ++s) {
            const npy_cdouble valueIn = data[static_cast<std::size_t>(r)*nSrc + s];
            const double realValue = npy_creal(valueIn);
            const double imagValue = npy_cimag(valueIn);
            Complex valueOut(0.0f, 0.0f);
            if (std::isfinite(realValue) && std::isfinite(imagValue)) {
                valueOut = Complex(static_cast<float>(realValue),
                                   static_cast<float>(imagValue));
            }
            output[static_cast<std::size_t>(r) +
                   static_cast<std::size_t>(s)*nRec] = valueOut;
        }
    }
    return true;
}

bool readBeamValues(PyObject* value, std::vector<Complex>& output) {
    output.clear();
    if (value == Py_None) {
        return true;
    }
    auto* array = reinterpret_cast<PyArrayObject*>(
        PyArray_FROM_OTF(value, NPY_CDOUBLE, NPY_ARRAY_IN_ARRAY));
    ArrayHandle handle(array);
    if (!array) {
        return false;
    }

    if (PyArray_NDIM(array) != 1 || PyArray_SIZE(array) <= 0) {
        PyErr_SetString(PyExc_ValueError,
                        "beam_values must be a non-empty one-dimensional array");
        return false;
    }

    const npy_intp count = PyArray_SIZE(array);
    const auto* data = static_cast<const npy_cdouble*>(PyArray_DATA(array));
    output.resize(static_cast<std::size_t>(count));
    for (npy_intp i = 0; i < count; ++i) {
        const double realValue = npy_creal(data[i]);
        const double imagValue = npy_cimag(data[i]);
        if (!std::isfinite(realValue) || !std::isfinite(imagValue)) {
            PyErr_SetString(PyExc_ValueError,
                            "beam_values must contain finite values");
            return false;
        }
        output[static_cast<std::size_t>(i)] = Complex(
            static_cast<float>(realValue), static_cast<float>(imagValue));
    }
    return true;
}

bool readDistortion(PyObject* value, int nx, int ny, int nTrans,
                    const char* name, std::vector<float>& output) {
    ArrayHandle array = asArray(value, NPY_DOUBLE, 3, name);
    if (!array.get()) {
        return false;
    }
    if (PyArray_DIM(array.get(), 0) != nx ||
        PyArray_DIM(array.get(), 1) != ny ||
        PyArray_DIM(array.get(), 2) != nTrans) {
        PyErr_Format(PyExc_ValueError,
                     "%s must have shape (nx, ny, n_transducers)", name);
        return false;
    }

    const double* data = static_cast<const double*>(PyArray_DATA(array.get()));
    output.resize(static_cast<std::size_t>(nx) * ny * nTrans);
    for (int x = 0; x < nx; ++x) {
        for (int y = 0; y < ny; ++y) {
            for (int t = 0; t < nTrans; ++t) {
                const std::size_t inputIndex =
                    (static_cast<std::size_t>(x)*ny + y)*nTrans + t;
                const std::size_t coreIndex =
                    static_cast<std::size_t>(x) +
                    static_cast<std::size_t>(y)*nx +
                    static_cast<std::size_t>(t)*nx*ny;
                const double valueIn = data[inputIndex];
                if (!std::isfinite(valueIn)) {
                    PyErr_Format(PyExc_ValueError,
                                 "%s must contain finite values", name);
                    return false;
                }
                output[coreIndex] = static_cast<float>(valueIn);
            }
        }
    }
    return true;
}

PyObject* makeOutput(const std::vector<Complex>& image, int nx, int ny) {
    npy_intp dimensions[2] = {nx, ny};
    auto* output = reinterpret_cast<PyArrayObject*>(
        PyArray_SimpleNew(2, dimensions, NPY_CFLOAT));
    if (!output) {
        return nullptr;
    }

    auto* data = static_cast<npy_cfloat*>(PyArray_DATA(output));
    for (int x = 0; x < nx; ++x) {
        for (int y = 0; y < ny; ++y) {
            const Complex value = image[static_cast<std::size_t>(x) +
                                        static_cast<std::size_t>(y)*nx];
            data[static_cast<std::size_t>(x)*ny + y] =
                npy_cpackf(value.real(), value.imag());
        }
    }
    return reinterpret_cast<PyObject*>(output);
}

PyObject* beamform(PyObject*, PyObject* args, PyObject* kwargs) {
    PyObject* kObject = nullptr;
    PyObject* sourcesObject = nullptr;
    PyObject* receiversObject = nullptr;
    PyObject* beamObject = Py_None;
    PyObject* sourceDistortionObject = Py_None;
    PyObject* receiverDistortionObject = Py_None;
    double freq = 0.0;
    double c0 = 0.0;
    int nx = 0;
    int ny = 0;
    double dx = 0.0;
    double cx = 0.0;
    double cy = 0.0;
    double dTheta = 0.0;

    static const char* keywords[] = {
        "k_mat", "freq", "c0", "sources", "receivers",
        "nx", "ny", "dx", "cx", "cy", "beam_values", "dtheta",
        "source_distortion", "receiver_distortion", nullptr
    };

    if (!PyArg_ParseTupleAndKeywords(
            args, kwargs, "OddOOiiddd|OdOO:beamform",
            const_cast<char**>(keywords),
            &kObject, &freq, &c0, &sourcesObject, &receiversObject,
            &nx, &ny, &dx, &cx, &cy, &beamObject, &dTheta,
            &sourceDistortionObject, &receiverDistortionObject)) {
        return nullptr;
    }

    if (freq <= 0.0 || c0 <= 0.0 || nx <= 0 || ny <= 0 || dx <= 0.0 ||
        !std::isfinite(freq) || !std::isfinite(c0) || !std::isfinite(dx) ||
        !std::isfinite(cx) || !std::isfinite(cy)) {
        PyErr_SetString(PyExc_ValueError,
                        "frequency, c0, grid size and spacing must be valid and positive");
        return nullptr;
    }

    std::vector<float> sx, sy, rx, ry;
    if (!readPoints(sourcesObject, "sources", sx, sy) ||
        !readPoints(receiversObject, "receivers", rx, ry)) {
        return nullptr;
    }
    const int nSrc = static_cast<int>(sx.size());
    const int nRec = static_cast<int>(rx.size());

    std::vector<Complex> kMat;
    if (!readKMatrix(kObject, nRec, nSrc, kMat)) {
        return nullptr;
    }

    std::vector<Complex> beamValues;
    if (!readBeamValues(beamObject, beamValues)) {
        return nullptr;
    }
    const int nBeam = static_cast<int>(beamValues.size());
    Complex* beamValuesPtr = nBeam > 0 ? beamValues.data() : nullptr;
    float dThetaFloat = 0.0f;
    if (nBeam > 0) {
        if (!std::isfinite(dTheta) || dTheta <= 0.0) {
            PyErr_SetString(
                PyExc_ValueError,
                "dtheta must be finite and positive when beam_values is supplied");
            return nullptr;
        }
        dThetaFloat = static_cast<float>(dTheta);
    }

    const float freqFloat = static_cast<float>(freq);
    const float c0Float = static_cast<float>(c0);
    const float dxFloat = static_cast<float>(dx);
    const float cxFloat = static_cast<float>(cx);
    const float cyFloat = static_cast<float>(cy);
    const bool hasSourceDistortion = sourceDistortionObject != Py_None;
    const bool hasReceiverDistortion = receiverDistortionObject != Py_None;

    std::vector<float> sourceDistortion;
    std::vector<float> receiverDistortion;
    if (hasSourceDistortion &&
        !readDistortion(sourceDistortionObject, nx, ny, nSrc,
                        "source_distortion", sourceDistortion)) {
        return nullptr;
    }
    if (hasReceiverDistortion &&
        !readDistortion(receiverDistortionObject, nx, ny, nRec,
                        "receiver_distortion", receiverDistortion)) {
        return nullptr;
    }

    std::vector<Complex> image(static_cast<std::size_t>(nx) * ny);
    const harbut::beamforming::Problem problem{
        {nx, ny, dxFloat, cxFloat, cyFloat},
        {nSrc, sx.data(), sy.data()},
        {nRec, rx.data(), ry.data()},
        kMat.data(),
        freqFloat,
        c0Float,
        sourceDistortion.empty() ? nullptr : sourceDistortion.data(),
        receiverDistortion.empty() ? nullptr : receiverDistortion.data(),
        {nBeam, dThetaFloat, beamValuesPtr}
    };

    try {
        PyThreadState* threadState = PyEval_SaveThread();
        try {
            harbut::beamforming::beamform(image.data(), problem);
        } catch (...) {
            PyEval_RestoreThread(threadState);
            throw;
        }
        PyEval_RestoreThread(threadState);
    } catch (const harbut::beamforming::Error& error) {
        PyErr_Format(PyExc_RuntimeError, "beamforming core error [%s]: %s",
                     error.id().c_str(), error.what());
        return nullptr;
    } catch (const std::exception& error) {
        PyErr_SetString(PyExc_RuntimeError, error.what());
        return nullptr;
    }

    return makeOutput(image, nx, ny);
}

PyCFunction keywordFunction(PyCFunctionWithKeywords function) {
    union Converter {
        PyCFunctionWithKeywords keywords;
        PyCFunction regular;
    } converter{};
    converter.keywords = function;
    return converter.regular;
}

PyMethodDef methods[] = {
    {"beamform", keywordFunction(beamform),
     METH_VARARGS | METH_KEYWORDS,
     "Run the C++ HARBUT beamforming core."},
    {nullptr, nullptr, 0, nullptr}
};

PyModuleDef module = {
    PyModuleDef_HEAD_INIT,
    "_beamforming",
    "Low-level C++ HARBUT beamforming bindings.",
    -1,
    methods,
    nullptr,
    nullptr,
    nullptr,
    nullptr
};

}  // namespace

PyMODINIT_FUNC PyInit__beamforming(void) {
    import_array();
    return PyModule_Create(&module);
}
