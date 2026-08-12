#pragma once

#include <complex>
#include <stdexcept>
#include <string>

namespace harbut::beamforming {

class Error : public std::runtime_error {
public:
    Error(std::string id, std::string message);

    const std::string& id() const noexcept;

private:
    std::string id_;
};

void beamform(std::complex<float>* bfImg,
              int npx, int npy, float dpx, float cpx, float cpy,
              int nSrc, int nRec,
              std::complex<float>* kMat,
              float freq, float c0,
              float* sx, float* sy, float* rx, float* ry,
              int nBeam = -1, float dThetaBeam = 0.0f,
              std::complex<float>* beamVals = nullptr);

void beamformOverlap(std::complex<float>* bfImg,
                     int npx, int npy, float dpx, float cpx, float cpy,
                     int nTrans,
                     std::complex<float>* kMat,
                     float freq, float c0,
                     float* tx, float* ty,
                     int nBeam = -1, float dThetaBeam = 0.0f,
                     std::complex<float>* beamVals = nullptr);

void beamformDist(std::complex<float>* bfImg,
                  int npx, int npy, float dpx, float cpx, float cpy,
                  int nSrc, int nRec,
                  std::complex<float>* kMat,
                  float freq, float c0,
                  float* sx, float* sy, float* rx, float* ry,
                  float* distS, float* distR,
                  int nBeam = -1, float dThetaBeam = 0.0f,
                  std::complex<float>* beamVals = nullptr);

void beamformDistOverlap(std::complex<float>* bfImg,
                         int npx, int npy, float dpx, float cpx, float cpy,
                         int nTrans,
                         std::complex<float>* kMat,
                         float freq, float c0,
                         float* tx, float* ty,
                         float* dist,
                         int nBeam = -1, float dThetaBeam = 0.0f,
                         std::complex<float>* beamVals = nullptr);

}  // namespace harbut::beamforming
