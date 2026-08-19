#include "mex.h"

#include "beamformingCore.h"

#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using Complex = std::complex<float>;

void requireDouble(const mxArray* value, const char* name) {
    if (!mxIsDouble(value) || mxIsSparse(value)) {
        mexErrMsgIdAndTxt("beamformingCpp:invalidType",
                          "%s must be a full double array.", name);
    }
}

double readScalar(const mxArray* value, const char* name) {
    requireDouble(value, name);
    if (mxGetNumberOfElements(value) != 1 || mxIsComplex(value)) {
        mexErrMsgIdAndTxt("beamformingCpp:invalidScalar",
                          "%s must be a real double scalar.", name);
    }
    return mxGetScalar(value);
}

std::vector<float> readRealVector(const mxArray* value,
                                  std::size_t expectedSize,
                                  const char* name) {
    requireDouble(value, name);
    if (mxIsComplex(value) || mxGetNumberOfElements(value) != expectedSize) {
        mexErrMsgIdAndTxt("beamformingCpp:invalidVector",
                          "%s must be a real vector with the expected length.",
                          name);
    }

    const double* input = mxGetPr(value);
    std::vector<float> output(expectedSize);
    for (std::size_t i = 0; i < expectedSize; ++i) {
        output[i] = static_cast<float>(input[i]);
    }
    return output;
}

std::vector<Complex> readComplexArray(const mxArray* value) {
    requireDouble(value, "kMat");

    const std::size_t count = mxGetNumberOfElements(value);
    const double* realPart = mxGetPr(value);
    const double* imagPart = mxGetPi(value);

    std::vector<Complex> output(count);
    for (std::size_t i = 0; i < count; ++i) {
        const double realValue = realPart[i];
        const double imagValue = imagPart ? imagPart[i] : 0.0;

        if (std::isfinite(realValue) && std::isfinite(imagValue)) {
            output[i] = Complex(static_cast<float>(realValue),
                                static_cast<float>(imagValue));
        } else {
            output[i] = Complex(0.0f, 0.0f);
        }
    }
    return output;
}

std::vector<Complex> readBeamValues(const mxArray* value) {
    requireDouble(value, "beamValues");

    const std::size_t count = mxGetNumberOfElements(value);
    const double* realPart = mxGetPr(value);
    const double* imagPart = mxGetPi(value);

    std::vector<Complex> output(count);
    for (std::size_t i = 0; i < count; ++i) {
        output[i] = Complex(static_cast<float>(realPart[i]),
                            static_cast<float>(imagPart ? imagPart[i] : 0.0));
    }
    return output;
}

bool hasDistortionShape(const mxArray* value,
                        std::size_t nx,
                        std::size_t ny,
                        std::size_t nTransducers) {
    if (!mxIsDouble(value) || mxIsComplex(value) || mxIsSparse(value)) {
        return false;
    }

    const mwSize nDims = mxGetNumberOfDimensions(value);
    const mwSize* dims = mxGetDimensions(value);

    if (nDims < 2 || dims[0] != nx || dims[1] != ny) {
        return false;
    }

    const std::size_t thirdDim = nDims >= 3 ? dims[2] : 1;
    if (thirdDim != nTransducers) {
        return false;
    }

    for (mwSize dim = 3; dim < nDims; ++dim) {
        if (dims[dim] != 1) {
            return false;
        }
    }

    return true;
}

std::vector<float> readDistortion(const mxArray* value,
                                  std::size_t nx,
                                  std::size_t ny,
                                  std::size_t nTransducers,
                                  const char* message) {
    if (!hasDistortionShape(value, nx, ny, nTransducers)) {
        mexErrMsgIdAndTxt("beamformingCpp:distWrongSize", "%s", message);
    }

    const std::size_t count = nx * ny * nTransducers;
    const double* input = mxGetPr(value);
    std::vector<float> output(count);
    for (std::size_t i = 0; i < count; ++i) {
        output[i] = static_cast<float>(input[i]);
    }
    return output;
}

void writeOutput(mxArray* output, const std::vector<Complex>& image) {
    double* realPart = mxGetPr(output);
    double* imagPart = mxGetPi(output);

    for (std::size_t i = 0; i < image.size(); ++i) {
        realPart[i] = image[i].real();
        imagPart[i] = image[i].imag();
    }
}

}  // namespace


void mexFunction(int nlhs, mxArray* plhs[],
                 int nrhs, const mxArray* prhs[]) {
    if (nrhs != 14 && nrhs != 15 && nrhs != 16) {
        mexErrMsgIdAndTxt("beamformingCpp:invalidNumInputs",
                          "14 to 16 inputs required.");
    }
    if (nlhs > 1) {
        mexErrMsgIdAndTxt("beamformingCpp:maxlhs",
                          "Too many output arguments.");
    }

    try {
        requireDouble(prhs[0], "kMat");
        if (mxGetNumberOfDimensions(prhs[0]) != 2) {
            mexErrMsgIdAndTxt("beamformingCpp:invalidKMat",
                              "kMat must be a two-dimensional matrix.");
        }

        const int nRec = static_cast<int>(mxGetM(prhs[0]));
        const int nSrc = static_cast<int>(mxGetN(prhs[0]));

        const float freq = static_cast<float>(readScalar(prhs[1], "freq"));
        const float c0 = static_cast<float>(readScalar(prhs[2], "c0"));
        const int npx = static_cast<int>(readScalar(prhs[7], "npx"));
        const int npy = static_cast<int>(readScalar(prhs[8], "npy"));
        const float dpx = static_cast<float>(readScalar(prhs[9], "dpx"));
        const float cpx = static_cast<float>(readScalar(prhs[10], "cpx"));
        const float cpy = static_cast<float>(readScalar(prhs[11], "cpy"));

        if (npx <= 0 || npy <= 0 || freq <= 0.0f || c0 <= 0.0f ||
            dpx <= 0.0f) {
            mexErrMsgIdAndTxt("beamformingCpp:invalidValue",
                              "Grid sizes, spacing, frequency and c0 must be positive.");
        }

        auto kMat = readComplexArray(prhs[0]);
        auto sx = readRealVector(prhs[3], nSrc, "sx");
        auto sy = readRealVector(prhs[4], nSrc, "sy");
        auto rx = readRealVector(prhs[5], nRec, "rx");
        auto ry = readRealVector(prhs[6], nRec, "ry");

        auto beamValues = readBeamValues(prhs[12]);
        float dTheta = static_cast<float>(readScalar(prhs[13], "dTheta"));
        int nBeamValues = static_cast<int>(beamValues.size());
        Complex* beamValuesPtr = beamValues.data();

        if (nBeamValues <= 0 || dTheta <= 0.0f) {
            nBeamValues = -1;
            dTheta = 0.0f;
            beamValuesPtr = nullptr;
        }

        std::vector<Complex> image(
            static_cast<std::size_t>(npx) * static_cast<std::size_t>(npy));

        std::vector<float> sourceDistortion;
        std::vector<float> receiverDistortion;
        if (nrhs >= 15) {
            sourceDistortion = readDistortion(
                prhs[14], npx, npy, nSrc,
                "Source distortion field has wrong size.");
        }
        if (nrhs == 16) {
            receiverDistortion = readDistortion(
                prhs[15], npx, npy, nRec,
                "Receiver distortion field has wrong size.");
        }

        const harbut::beamforming::Problem problem{
            {npx, npy, dpx, cpx, cpy},
            {nSrc, sx.data(), sy.data()},
            {nRec, rx.data(), ry.data()},
            kMat.data(),
            freq,
            c0,
            sourceDistortion.empty() ? nullptr : sourceDistortion.data(),
            receiverDistortion.empty() ? nullptr : receiverDistortion.data(),
            {nBeamValues > 0 ? nBeamValues : 0, dTheta, beamValuesPtr}
        };

        harbut::beamforming::beamform(image.data(), problem);

        if (nlhs == 1) {
            plhs[0] = mxCreateDoubleMatrix(
                static_cast<mwSize>(npx),
                static_cast<mwSize>(npy),
                mxCOMPLEX);
            writeOutput(plhs[0], image);
        }
    } catch (const harbut::beamforming::Error& error) {
        const std::string id = "beamformingCpp:" + error.id();
        mexErrMsgIdAndTxt(id.c_str(), "%s", error.what());
    } catch (const std::exception& error) {
        mexErrMsgIdAndTxt("beamformingCpp:cppError", "%s", error.what());
    }
}
