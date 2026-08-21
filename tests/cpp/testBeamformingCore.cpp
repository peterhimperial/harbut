#include "beamformingCore.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace bf = harbut::beamforming;
using Complex = bf::Complex;

namespace {

constexpr float pi = 3.14159265358979323846f;
constexpr int nx = 9;
constexpr int ny = 7;
constexpr float dx = 1.0e-3f;
constexpr float frequency = 180.0e3f;
constexpr float c0 = 1500.0f;
constexpr int nSources = 6;
constexpr int nReceivers = 7;
constexpr float arrayRadius = 12.0e-3f;

struct Data {
    std::vector<float> sx = std::vector<float>(nSources);
    std::vector<float> sy = std::vector<float>(nSources);
    std::vector<float> rx = std::vector<float>(nReceivers);
    std::vector<float> ry = std::vector<float>(nReceivers);
    std::vector<Complex> kGeneral = std::vector<Complex>(
        static_cast<std::size_t>(nReceivers)*nSources);
    std::vector<Complex> kOverlap = std::vector<Complex>(
        static_cast<std::size_t>(nSources)*nSources);
    std::vector<float> sourceDistortion = std::vector<float>(
        static_cast<std::size_t>(nx)*ny*nSources);
    std::vector<float> receiverDistortion = std::vector<float>(
        static_cast<std::size_t>(nx)*ny*nReceivers);
};

Data makeData() {
    Data data;
    for (int i = 0; i < nSources; ++i) {
        const float angle = static_cast<float>(i)*2.0f*pi/nSources;
        data.sx[i] = arrayRadius*std::cos(angle);
        data.sy[i] = arrayRadius*std::sin(angle);
    }
    for (int i = 0; i < nReceivers; ++i) {
        const float angle = (static_cast<float>(i) + 0.23f)*2.0f*pi/nReceivers;
        data.rx[i] = arrayRadius*std::cos(angle);
        data.ry[i] = arrayRadius*std::sin(angle);
    }

    for (int source = 0; source < nSources; ++source) {
        const int s = source + 1;
        for (int receiver = 0; receiver < nReceivers; ++receiver) {
            const int r = receiver + 1;
            const float amplitude = 1.0e-4f *
                (1.0f + 0.07f*std::cos(0.3f*r - 0.17f*s));
            const float phase = 0.13f*r + 0.09f*s + 0.021f*r*s;
            data.kGeneral[receiver + source*nReceivers] =
                amplitude*Complex(std::cos(phase), std::sin(phase));
        }
        for (int receiver = 0; receiver < nSources; ++receiver) {
            const int r = receiver + 1;
            const float amplitude = 1.0e-4f *
                (1.0f + 0.05f*std::cos(0.28f*r - 0.15f*s));
            const float phase = 0.11f*r + 0.08f*s + 0.019f*r*s;
            data.kOverlap[receiver + source*nSources] =
                amplitude*Complex(std::cos(phase), std::sin(phase));
        }
    }

    for (int transducer = 0; transducer < nSources; ++transducer) {
        for (int y = 0; y < ny; ++y) {
            for (int x = 0; x < nx; ++x) {
                const std::size_t index = x + nx*(y + ny*transducer);
                data.sourceDistortion[index] = 2.0e-8f*std::sin(
                    0.31f*x + 0.27f*y + 0.19f*transducer);
            }
        }
    }
    for (int transducer = 0; transducer < nReceivers; ++transducer) {
        for (int y = 0; y < ny; ++y) {
            for (int x = 0; x < nx; ++x) {
                const std::size_t index = x + nx*(y + ny*transducer);
                data.receiverDistortion[index] = 2.0e-8f*std::cos(
                    0.23f*x - 0.21f*y + 0.17f*transducer);
            }
        }
    }
    return data;
}

bf::Problem makeProblem(const Data& data,
                        bool overlap,
                        bool distorted,
                        bf::BeamPatternView beam = {}) {
    return {
        {nx, ny, dx, 0.0f, 0.0f},
        {nSources, data.sx.data(), data.sy.data()},
        overlap
            ? bf::ArrayView{nSources, data.sx.data(), data.sy.data()}
            : bf::ArrayView{nReceivers, data.rx.data(), data.ry.data()},
        overlap ? data.kOverlap.data() : data.kGeneral.data(),
        frequency,
        c0,
        distorted ? data.sourceDistortion.data() : nullptr,
        distorted && !overlap ? data.receiverDistortion.data() : nullptr,
        beam
    };
}

std::vector<Complex> run(const bf::Problem& problem) {
    std::vector<Complex> image(static_cast<std::size_t>(nx)*ny);
    bf::beamform(image.data(), problem);
    return image;
}

void require(bool condition, const std::string& message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

float maxDifference(const std::vector<Complex>& a,
                    const std::vector<Complex>& b) {
    require(a.size() == b.size(), "Image sizes differ");
    float result = 0.0f;
    for (std::size_t i = 0; i < a.size(); ++i) {
        result = std::max(result, std::abs(a[i] - b[i]));
    }
    return result;
}

void compareSnapshot(const char* name,
                     const std::vector<Complex>& image,
                     float expectedMaxMagnitude,
                     Complex expectedPixel,
                     Complex expectedSum) {
    float maxMagnitude = 0.0f;
    Complex sum(0.0f, 0.0f);
    for (const Complex value : image) {
        maxMagnitude = std::max(maxMagnitude, std::abs(value));
        sum += value;
    }
    const Complex pixel = image[2 + 3*nx];

    constexpr float scalarTolerance = 2.0e-5f;
    constexpr float sumTolerance = 1.0e-4f;
    require(std::fabs(maxMagnitude - expectedMaxMagnitude) <= scalarTolerance,
            std::string(name) + ": max magnitude changed");
    require(std::abs(pixel - expectedPixel) <= scalarTolerance,
            std::string(name) + ": selected pixel changed");
    require(std::abs(sum - expectedSum) <= sumTolerance,
            std::string(name) + ": image sum changed");
    std::cout << name << " snapshot passed\n";
}

void testSnapshots(const Data& data) {
    compareSnapshot(
        "general homogeneous", run(makeProblem(data, false, false)),
        0.5910397768f, {0.0845122486f, 0.0683945417f},
        {6.5598282814f, 1.5233708620f});
    compareSnapshot(
        "general distorted", run(makeProblem(data, false, true)),
        0.5886631012f, {0.0868827775f, 0.0651434138f},
        {6.5831661224f, 1.3803391457f});
    compareSnapshot(
        "overlap homogeneous", run(makeProblem(data, true, false)),
        0.5873247981f, {0.0961159021f, 0.0361099280f},
        {6.5891489983f, 0.1083936170f});
    compareSnapshot(
        "overlap distorted", run(makeProblem(data, true, true)),
        0.5853944421f, {0.0972103179f, 0.0324262567f},
        {6.5920739174f, 0.0024471916f});
}

void testUnitBeam(const Data& data) {
    std::vector<Complex> values(91, Complex(1.0f, 0.0f));
    const bf::BeamPatternView beam{91, pi/180.0f, values.data()};

    for (const bool overlap : {false, true}) {
        for (const bool distorted : {false, true}) {
            const auto baseline = run(makeProblem(data, overlap, distorted));
            const auto withBeam = run(makeProblem(data, overlap, distorted, beam));
            require(maxDifference(baseline, withBeam) <= 2.0e-6f,
                    "Unit beam changed beamforming result");
        }
    }
    std::cout << "unit-beam equivalence passed\n";
}

void testDistortionRequirements(const Data& data) {
    auto problem = makeProblem(data, false, false);
    problem.sourceDistortion = data.sourceDistortion.data();
    bool threw = false;
    try {
        (void)run(problem);
    } catch (const bf::Error& error) {
        threw = error.id() == "invalidDistortion";
    }
    require(threw, "Missing receiver distortion was not rejected");

    problem = makeProblem(data, true, true);
    problem.receiverDistortion = nullptr;
    (void)run(problem);
    std::cout << "distortion validation passed\n";
}

void requireCoreError(const bf::Problem& problem,
                      const std::string& expectedId,
                      const std::string& message) {
    bool threw = false;
    try {
        (void)run(problem);
    } catch (const bf::Error& error) {
        threw = error.id() == expectedId;
    }
    require(threw, message);
}

void testArrayValidation(const Data& data) {
    auto problem = makeProblem(data, true, false);
    problem.sources.size = 1;
    problem.receivers.size = 1;
    requireCoreError(problem, "invalidArray",
                     "One-transducer geometry was not rejected");

    problem = makeProblem(data, true, false);
    problem.sources.size = 2;
    problem.receivers.size = 2;
    requireCoreError(problem, "invalidArray",
                     "Two-transducer geometry was not rejected");

    std::vector<float> duplicateX = data.sx;
    std::vector<float> duplicateY = data.sy;
    duplicateX[2] = duplicateX[1];
    duplicateY[2] = duplicateY[1];
    problem = makeProblem(data, false, false);
    problem.sources = {nSources, duplicateX.data(), duplicateY.data()};
    requireCoreError(problem, "invalidArray",
                     "Duplicate transducer coordinates were not rejected");

    std::vector<float> nonFiniteX = data.sx;
    nonFiniteX[1] = std::numeric_limits<float>::infinity();
    problem = makeProblem(data, false, false);
    problem.sources = {nSources, nonFiniteX.data(), data.sy.data()};
    requireCoreError(problem, "invalidArray",
                     "Non-finite transducer coordinates were not rejected");
    std::cout << "array validation passed\n";
}

void testBeamValidation(const Data& data) {
    std::vector<Complex> values(3, Complex(1.0f, 0.0f));
    auto problem = makeProblem(
        data, false, false, {3, 0.0f, values.data()});
    requireCoreError(problem, "invalidBeam",
                     "Non-positive beam spacing was not rejected");

    values[1] = Complex(std::numeric_limits<float>::quiet_NaN(), 0.0f);
    problem = makeProblem(
        data, false, false, {3, pi/180.0f, values.data()});
    requireCoreError(problem, "invalidBeam",
                     "Non-finite beam sample was not rejected");
    std::cout << "beam validation passed\n";
}

void testSampleValidation(const Data& data) {
    Data invalid = data;
    invalid.kGeneral[0] = Complex(
        std::numeric_limits<float>::quiet_NaN(), 0.0f);
    requireCoreError(makeProblem(invalid, false, false), "invalidKMatrix",
                     "Non-finite scattering sample was not rejected");

    invalid = data;
    invalid.sourceDistortion[0] =
        std::numeric_limits<float>::quiet_NaN();
    requireCoreError(makeProblem(invalid, false, true), "invalidDistortion",
                     "Non-finite distortion sample was not rejected");
    std::cout << "sample validation passed\n";
}

}  // namespace

int main() {
    try {
        const Data data = makeData();
        testSnapshots(data);
        testUnitBeam(data);
        testDistortionRequirements(data);
        testArrayValidation(data);
        testBeamValidation(data);
        testSampleValidation(data);
        std::cout << "All beamforming core tests passed.\n";
        return EXIT_SUCCESS;
    } catch (const std::exception& error) {
        std::cerr << "Beamforming core test failed: " << error.what() << '\n';
        return EXIT_FAILURE;
    }
}
