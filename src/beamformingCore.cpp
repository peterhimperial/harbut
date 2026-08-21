#include "beamformingCore.h"

#include <Eigen/Core>

#include <algorithm>
#include <cmath>
#include <complex>
#include <utility>
#include <vector>

namespace harbut::beamforming {

namespace {

constexpr float pi = 3.14159265358979323846f;

struct ArrayGeometry {
    std::vector<float> tangentX;
    std::vector<float> tangentY;
    std::vector<float> tangentLength;
};

bool finitePositive(float value) {
    return std::isfinite(value) && value > 0.0f;
}

bool finiteComplex(Complex value) {
    return std::isfinite(value.real()) && std::isfinite(value.imag());
}

void validateArray(const ArrayView& array, const char* name) {
    if (array.size < 3 || array.x == nullptr || array.y == nullptr) {
        throw Error("invalidArray", std::string(name) +
                    " must contain at least three transducers");
    }
    for (int i = 0; i < array.size; ++i) {
        if (!std::isfinite(array.x[i]) || !std::isfinite(array.y[i])) {
            throw Error("invalidArray", std::string(name) +
                        " coordinates must be finite");
        }
        for (int j = 0; j < i; ++j) {
            if (array.x[i] == array.x[j] && array.y[i] == array.y[j]) {
                throw Error("invalidArray", std::string(name) +
                            " coordinates must be distinct");
            }
        }
    }
}

void validateProblem(const Complex* image, const Problem& problem) {
    if (image == nullptr) {
        throw Error("invalidOutput", "Output image pointer is null");
    }
    if (problem.grid.nx <= 0 || problem.grid.ny <= 0 ||
        !finitePositive(problem.grid.dx) ||
        !std::isfinite(problem.grid.centreX) ||
        !std::isfinite(problem.grid.centreY)) {
        throw Error("invalidGrid", "Grid size, spacing and centre must be valid");
    }
    if (!finitePositive(problem.frequency) ||
        !finitePositive(problem.referenceVelocity)) {
        throw Error("invalidPhysics", "Frequency and reference velocity must be positive");
    }
    validateArray(problem.sources, "Source array");
    validateArray(problem.receivers, "Receiver array");
    if (problem.kMatrix == nullptr) {
        throw Error("invalidKMatrix", "Scattering matrix pointer is null");
    }
    const std::size_t matrixSize =
        static_cast<std::size_t>(problem.sources.size) *
        static_cast<std::size_t>(problem.receivers.size);
    for (std::size_t i = 0; i < matrixSize; ++i) {
        if (!finiteComplex(problem.kMatrix[i])) {
            throw Error("invalidKMatrix",
                        "Scattering matrix samples must be finite");
        }
    }
    if (problem.beam.size < 0) {
        throw Error("invalidBeam", "Beam sample count must not be negative");
    }
    if (problem.beam.size > 0) {
        if (problem.beam.values == nullptr ||
            !finitePositive(problem.beam.dTheta)) {
            throw Error("invalidBeam",
                        "Beam samples require positive finite angular spacing");
        }
        for (int i = 0; i < problem.beam.size; ++i) {
            if (!finiteComplex(problem.beam.values[i])) {
                throw Error("invalidBeam", "Beam samples must be finite");
            }
        }
    }
}

void validateDistortion(const float* distortion,
                        std::size_t count,
                        const char* name) {
    if (distortion == nullptr) {
        return;
    }
    for (std::size_t i = 0; i < count; ++i) {
        if (!std::isfinite(distortion[i])) {
            throw Error("invalidDistortion",
                        std::string(name) + " samples must be finite");
        }
    }
}

bool arraysOverlap(const ArrayView& sources,
                   const ArrayView& receivers,
                   float maxError) {
    if (sources.size != receivers.size) {
        return false;
    }
    for (int i = 0; i < sources.size; ++i) {
        if (std::fabs(sources.x[i] - receivers.x[i]) > maxError ||
            std::fabs(sources.y[i] - receivers.y[i]) > maxError) {
            return false;
        }
    }
    return true;
}

ArrayGeometry calculateGeometry(const ArrayView& array) {
    const int nTrans = array.size;
    ArrayGeometry geometry{
        std::vector<float>(nTrans, 0.0f),
        std::vector<float>(nTrans, 0.0f),
        std::vector<float>(nTrans, 0.0f)};

    std::vector<float> gaps(nTrans, 0.0f);
    std::vector<float> diffX(nTrans, 0.0f);
    std::vector<float> diffY(nTrans, 0.0f);
    float totalGap = 0.0f;

    for (int i = 0; i < nTrans; ++i) {
        const int previous = (i - 1 + nTrans) % nTrans;
        diffX[i] = array.x[i] - array.x[previous];
        diffY[i] = array.y[i] - array.y[previous];
        gaps[i] = std::sqrt(diffX[i]*diffX[i] + diffY[i]*diffY[i]);
        totalGap += gaps[i];
    }
    const float meanGap = totalGap / nTrans;

    std::vector<float> preX(nTrans, 0.0f);
    std::vector<float> preY(nTrans, 0.0f);
    std::vector<float> postX(nTrans, 0.0f);
    std::vector<float> postY(nTrans, 0.0f);

    for (int i = 0; i < nTrans; ++i) {
        const int next = (i + 1) % nTrans;
        if (gaps[i] > meanGap*10.0f) {
            if (gaps[next] > meanGap*10.0f) {
                throw Error("arrayDefn", "Adjacent large gaps found in array");
            }
            preX[i] = diffX[next];
            preY[i] = diffY[next];
        } else {
            preX[i] = diffX[i];
            preY[i] = diffY[i];
        }

        if (gaps[next] > meanGap*10.0f) {
            postX[i] = diffX[i];
            postY[i] = diffY[i];
        } else {
            postX[i] = diffX[next];
            postY[i] = diffY[next];
        }
    }

    for (int i = 0; i < nTrans; ++i) {
        geometry.tangentX[i] = 0.5f*(preX[i] + postX[i]);
        geometry.tangentY[i] = 0.5f*(preY[i] + postY[i]);
        geometry.tangentLength[i] = std::sqrt(
            geometry.tangentX[i]*geometry.tangentX[i] +
            geometry.tangentY[i]*geometry.tangentY[i]);
        if (!finitePositive(geometry.tangentLength[i])) {
            throw Error("arrayDefn",
                        "Array geometry produced a degenerate transducer tangent");
        }
    }
    return geometry;
}

bool beamEnabled(const BeamPatternView& beam) {
    return beam.size > 0;
}

void fillSteeringRow(Eigen::MatrixXcf& steering,
                     int yIndex,
                     const Grid& grid,
                     const ArrayView& array,
                     const ArrayGeometry& geometry,
                     float k0,
                     float omega,
                     float bigPiFactor,
                     const float* distortion,
                     const BeamPatternView& beam) {
    const float halfX = 0.5f*(grid.nx - 1);
    const float halfY = 0.5f*(grid.ny - 1);
    const float y = (yIndex - halfY)*grid.dx + grid.centreY;
    const float smallOffset = grid.dx*0.01f;
    const std::size_t fieldSize =
        static_cast<std::size_t>(grid.nx) * static_cast<std::size_t>(grid.ny);

    for (int transducer = 0; transducer < array.size; ++transducer) {
        const float* distortionRow = nullptr;
        if (distortion != nullptr) {
            distortionRow = distortion +
                static_cast<std::size_t>(yIndex)*grid.nx +
                static_cast<std::size_t>(transducer)*fieldSize;
        }

        const float ay = y - array.y[transducer];
        const float ySquared = ay*ay;
        float x = (-halfX - 1.0f)*grid.dx + grid.centreX;

        for (int xIndex = 0; xIndex < grid.nx; ++xIndex) {
            x += grid.dx;
            const float ax = x - array.x[transducer];
            const float radius = std::sqrt(ax*ax + ySquared);
            const float cross = ax*geometry.tangentY[transducer] -
                                ay*geometry.tangentX[transducer];
            const float angularProjection =
                cross / ((radius + smallOffset)*(radius + smallOffset));

            float phase = -k0*radius - 0.25f*pi;
            if (distortionRow != nullptr) {
                phase -= omega*distortionRow[xIndex];
            }
            const Complex steeringValue =
                bigPiFactor*std::sqrt(radius)*
                Complex(std::cos(phase), std::sin(phase))*angularProjection;

            if (beamEnabled(beam)) {
                const float transducerAngle = std::acos(
                    std::fabs(cross)/(radius + smallOffset)/
                    geometry.tangentLength[transducer]);
                const int beamIndex = static_cast<int>(std::round(
                    std::fabs(transducerAngle)/beam.dTheta));
                steering(xIndex, transducer) =
                    beamIndex < beam.size ? steeringValue*beam.values[beamIndex]
                                          : Complex(0.0f, 0.0f);
            } else {
                steering(xIndex, transducer) = steeringValue;
            }
        }
    }
}

}  // namespace

Error::Error(std::string id, std::string message)
    : std::runtime_error(std::move(message)), id_(std::move(id)) {}

const std::string& Error::id() const noexcept {
    return id_;
}

void beamform(Complex* image, const Problem& problem) {
    validateProblem(image, problem);

    const float maxOverlapError =
        (problem.referenceVelocity/problem.frequency) * 1e-4f;
    const bool overlap = arraysOverlap(
        problem.sources, problem.receivers, maxOverlapError);

    const bool hasSourceDistortion = problem.sourceDistortion != nullptr;
    const bool hasReceiverDistortion = problem.receiverDistortion != nullptr;
    if (!overlap && hasSourceDistortion != hasReceiverDistortion) {
        throw Error("invalidDistortion",
                    "Non-colocated arrays require both source and receiver distortion fields");
    }
    if (overlap && !hasSourceDistortion && hasReceiverDistortion) {
        throw Error("invalidDistortion",
                    "Colocated arrays require a source distortion field");
    }

    const std::size_t fieldSize =
        static_cast<std::size_t>(problem.grid.nx) *
        static_cast<std::size_t>(problem.grid.ny);
    validateDistortion(problem.sourceDistortion,
                       fieldSize * problem.sources.size,
                       "Source distortion");
    if (!overlap) {
        validateDistortion(problem.receiverDistortion,
                           fieldSize * problem.receivers.size,
                           "Receiver distortion");
    }

    Eigen::setNbThreads(1);

    const int nSources = problem.sources.size;
    const int nReceivers = problem.receivers.size;
    Eigen::Map<const Eigen::MatrixXcf> kMatrix(
        problem.kMatrix, nReceivers, nSources);

    const float k0 = 2.0f*pi*problem.frequency/problem.referenceVelocity;
    const float omega = 2.0f*pi*problem.frequency;
    const float bigPiFactor = -std::sqrt(8.0f*pi*k0);

    const ArrayGeometry sourceGeometry = calculateGeometry(problem.sources);
    const ArrayGeometry receiverGeometry = overlap
        ? sourceGeometry
        : calculateGeometry(problem.receivers);

    Eigen::MatrixXcf sourceSteering;
    Eigen::MatrixXcf receiverSteering;
    Eigen::MatrixXcf product;

    #pragma omp parallel private(sourceSteering, receiverSteering, product)
    {
        sourceSteering.resize(problem.grid.nx, nSources);
        if (!overlap) {
            receiverSteering.resize(problem.grid.nx, nReceivers);
        }
        product.resize(problem.grid.nx, nSources);

        #pragma omp for schedule(dynamic)
        for (int yIndex = 0; yIndex < problem.grid.ny; ++yIndex) {
            fillSteeringRow(
                sourceSteering, yIndex, problem.grid,
                problem.sources, sourceGeometry,
                k0, omega, bigPiFactor,
                problem.sourceDistortion, problem.beam);

            Eigen::MatrixXcf* receiver = &sourceSteering;
            if (!overlap) {
                fillSteeringRow(
                    receiverSteering, yIndex, problem.grid,
                    problem.receivers, receiverGeometry,
                    k0, omega, bigPiFactor,
                    problem.receiverDistortion, problem.beam);
                receiver = &receiverSteering;
            }

            product.noalias() = (*receiver) * kMatrix;

            Complex* outputRow = image +
                static_cast<std::size_t>(yIndex)*problem.grid.nx;
            for (int xIndex = 0; xIndex < problem.grid.nx; ++xIndex) {
                outputRow[xIndex] = product.row(xIndex).conjugate().dot(
                    sourceSteering.row(xIndex));
            }
        }
    }
}

}  // namespace harbut::beamforming
