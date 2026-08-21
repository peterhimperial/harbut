#pragma once

#include <complex>
#include <stdexcept>
#include <string>

namespace harbut::beamforming {

using Complex = std::complex<float>;

class Error : public std::runtime_error {
public:
    Error(std::string id, std::string message);

    const std::string& id() const noexcept;

private:
    std::string id_;
};

struct Grid {
    int nx;
    int ny;
    float dx;
    float centreX;
    float centreY;
};

struct ArrayView {
    int size;
    const float* x;
    const float* y;
};

struct BeamPatternView {
    int size = 0;
    float dTheta = 0.0f;
    const Complex* values = nullptr;
};

struct Problem {
    Grid grid;
    ArrayView sources;
    ArrayView receivers;
    const Complex* kMatrix;
    float frequency;
    float referenceVelocity;
    const float* sourceDistortion = nullptr;
    const float* receiverDistortion = nullptr;
    BeamPatternView beam;
};

// Run HARBUT beamforming. Spatial output and distortion fields use x-fast
// storage: x + nx*(y + ny*transducer). kMatrix is receiver-first/source-second
// and stored column-major as receiver + nReceivers*source.
//
// Colocated source/receiver arrays are detected internally and use the
// specialised overlap path. If distortion is supplied for a non-colocated
// problem, both sourceDistortion and receiverDistortion are required. For a
// colocated problem sourceDistortion alone is sufficient.
//
// Each array requires at least three finite, distinct coordinates and must
// produce a finite non-zero neighbour-derived tangent at every transducer.
// Callers own all pointed-to storage and must provide kMatrix and distortion
// buffers consistent with the dimensions in Problem. Scattering, beam and
// supplied distortion samples must be finite.
void beamform(Complex* image, const Problem& problem);

}  // namespace harbut::beamforming
