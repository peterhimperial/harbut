#include "beamformingCore.h"

#include <Eigen/Core>

#include <cmath>
#include <complex>
#include <iostream>
#include <utility>
#include <vector>

namespace harbut::beamforming {

namespace {
constexpr float pi = 3.14159265358979323846f;
}

Error::Error(std::string id, std::string message)
    : std::runtime_error(std::move(message)), id_(std::move(id)) {}

const std::string& Error::id() const noexcept {
    return id_;
}

void getGaps(int nTrans, float * tx, float * ty, float * bx, float * by, float * br) {
	
    float totGap = 0;
    std::vector<float> gaps(nTrans,0);
    std::vector<float> diffx(nTrans,0);
    std::vector<float> diffy(nTrans,0);
    for (int cnt = 0; cnt < nTrans; cnt++) {
        int pCnt = (cnt - 1 + nTrans)%nTrans;
        diffx[cnt] = tx[cnt]-tx[pCnt];
        diffy[cnt] = ty[cnt]-ty[pCnt];

        gaps[cnt] = std::sqrt(diffx[cnt]*diffx[cnt]+diffy[cnt]*diffy[cnt]);
        totGap += gaps[cnt];
    }
    float meanGap = totGap/nTrans;

    std::vector<float> preDiffx(nTrans,0);
    std::vector<float> preDiffy(nTrans,0);
    std::vector<float> postDiffx(nTrans,0);
    std::vector<float> postDiffy(nTrans,0);

    for (int cnt = 0; cnt < nTrans; cnt++) {
        int nCnt = (cnt + 1)%nTrans;
        if (gaps[cnt] > meanGap*10) {
            //std::cout << "Gap found " << cnt  << std::endl;
            if (gaps[nCnt] > meanGap*10) {
                //should throw error here - two adjacent large gaps
                //std::cout << "Error" << std::endl;
                throw Error("arrayDefn", "Adjacent large gaps found in array");
            }
            preDiffx[cnt] = diffx[nCnt];
            preDiffy[cnt] = diffy[nCnt];
        } else {
            //std::cout << "No gap found " << cnt  << std::endl;
            preDiffx[cnt] = diffx[cnt];
            preDiffy[cnt] = diffy[cnt];
        }

        if (gaps[nCnt] > meanGap*10) {
            postDiffx[cnt] = diffx[cnt];
            postDiffy[cnt] = diffy[cnt];
        } else {
            postDiffx[cnt] = diffx[nCnt];
            postDiffy[cnt] = diffy[nCnt];
        }
    }

    for (int cnt = 0; cnt < nTrans; cnt++) {
        bx[cnt] = 0.5*(preDiffx[cnt]+postDiffx[cnt]);
        by[cnt] = 0.5*(preDiffy[cnt]+postDiffy[cnt]);
        br[cnt] = std::sqrt(bx[cnt]*bx[cnt] + by[cnt]*by[cnt]);

        //std::cout << cnt << std::endl;

        //std::cout << cnt << ": " << tx[cnt] << ", " << ty[cnt] << " - " << bx[cnt] << ", " << by[cnt] << "   " << br[cnt] << std::endl;
        //std::cout << preDiffx[cnt] << "  " << postDiffy[cnt] << std::endl;
    }
}



void beamform(std::complex<float> * bfImg,
              int npx, int npy, float dpx, float cpx, float cpy,
              int nSrc, int nRec,
              std::complex<float> * kMat,
              float freq, float c0,
              float * sx, float * sy, float * rx, float * ry,
              int nBeam, float dThetaBeam, std::complex<float> * beamVals) {

    //std::cout << "BF" << std::endl;

    Eigen::setNbThreads(1);

    Eigen::MatrixXcf kMatEig(nRec,nSrc);

    for (int sCnt = 0; sCnt < nSrc; sCnt++)
        for (int rCnt = 0; rCnt < nRec; rCnt++)
            kMatEig(rCnt,sCnt) = kMat[rCnt+sCnt*nRec];


    float k0 = 2 * pi * freq / c0;
    float omega = 2*pi*freq;

    float bigPiFact = -std::sqrt(8*pi*k0);

    Eigen::MatrixXcf aMat;
    float mx = 0.5f*(npx-1);
    float my = 0.5f*(npy-1);

    //set up transducer vectors
    std::vector<float> bxs(nSrc);
    std::vector<float> bys(nSrc);
    std::vector<float> brs(nSrc);
    std::vector<float> bxr(nRec);
    std::vector<float> byr(nRec);
    std::vector<float> brr(nRec);

    getGaps(nSrc, sx, sy, bxs.data(), bys.data(), brs.data());
    getGaps(nRec, rx, ry, bxr.data(), byr.data(), brr.data());



    Eigen::MatrixXcf steerSrc;
    Eigen::MatrixXcf steerRec;
    float smallOffset = dpx*0.01f;

    #pragma omp parallel private(steerSrc, steerRec, aMat)
    {
        steerSrc.resize(npx,nSrc);
        steerRec.resize(npx,nRec);
        aMat.resize(npx,nSrc);
        #pragma omp for schedule(dynamic)
        for (int yCnt = 0; yCnt < npy; yCnt++) {
            std::complex<float> * imRow = &(bfImg[yCnt*npx]);
            float yl = (yCnt - my)*dpx + cpy;
            //generate the steering functions for the row
            //loop through receivers

            for (int sCnt = 0; sCnt < nSrc; sCnt++) {
                //take this outside the loop for speed
                float ay = yl-sy[sCnt];
                float ySqFact = ay*ay;


                //get most of the calculations outside inner loop
                float xl = (-mx-1)*dpx + cpx;
                for (int xCnt = 0; xCnt < npx; xCnt++) {
                    xl+=dpx;
                    float ax = xl-sx[sCnt];
                    float r = std::sqrt(ax*ax + ySqFact);
                    float cross=ax*bys[sCnt] - ay*bxs[sCnt];
                    float angProj = cross/((r+smallOffset)*(r+smallOffset));


                    std::complex<float> steerVal = bigPiFact*std::sqrt(r)*std::complex<float>(std::cos(-k0*r-0.25f*pi),std::sin(-k0*r-0.25f*pi))*angProj;

                    if (nBeam > 0) {
                        float transAng = std::acos( std::fabs(cross)/(r+smallOffset)/brs[sCnt] );
                        int beamSel = (int)std::round(std::fabs(transAng)/dThetaBeam);

                        if (beamSel < nBeam) {
                            steerSrc(xCnt,sCnt) = steerVal*(beamVals[beamSel]);
                        } else {
                            steerSrc(xCnt,sCnt) = 0;
                        }
                    } else {
                        steerSrc(xCnt,sCnt) = steerVal;
                    }
                }
            }

            for (int rCnt = 0; rCnt < nRec; rCnt++) {
                //take this outside the loop for speed
                float ay = yl-ry[rCnt];
                float ySqFact = ay*ay;
                //ySqFact = (yl-ry[rCnt])*(yl-ry[rCnt]);


                //get most of the calculations outside inner loop
                float xl = (-mx-1)*dpx + cpx;
                for (int xCnt = 0; xCnt < npx; xCnt++) {
                    xl+=dpx;
                    float ax = xl-rx[rCnt];
                    float r = std::sqrt(ax*ax + ySqFact);
                    float cross=ax*byr[rCnt] - ay*bxr[rCnt];
                    float angProj = cross/((r+smallOffset)*(r+smallOffset));

                    float transAng = std::acos( std::fabs(cross)/(r+smallOffset)/brr[rCnt] );
                    int beamSel = (int)std::round(std::fabs(transAng)/dThetaBeam);

                    std::complex<float> steerVal = bigPiFact*std::sqrt(r)*std::complex<float>(std::cos(-k0*r-0.25f*pi),std::sin(-k0*r-0.25f*pi))*angProj;

                    if (nBeam > 0) {
                        float transAng = std::acos( std::fabs(cross)/(r+smallOffset)/brr[rCnt] );
                        int beamSel = (int)std::round(std::fabs(transAng)/dThetaBeam);
                        if (beamSel < nBeam) {
                            steerRec(xCnt,rCnt) = steerVal*(beamVals[beamSel]);
                        } else {
                            steerRec(xCnt,rCnt) = 0;
                        }
                    } else {
                        steerRec(xCnt,rCnt) = steerVal;
                    }

                }
            }
            aMat.noalias() = steerRec*kMatEig;

            for (int xCnt = 0; xCnt < npx; xCnt++) {
                imRow[xCnt] = aMat.row(xCnt).conjugate().dot(steerSrc.row(xCnt));
            }
        }
    }

    
    
    
    
    
    
}



void beamformOverlap(std::complex<float> * bfImg,
              int npx, int npy, float dpx, float cpx, float cpy,
              int nTrans,
              std::complex<float> * kMat,
              float freq, float c0,
              float * tx, float * ty,
              int nBeam, float dThetaBeam, std::complex<float> * beamVals) {

    std::cout << "BFOL" << std::endl;

    Eigen::setNbThreads(1);

    Eigen::MatrixXcf kMatEig(nTrans,nTrans);

    for (int sCnt = 0; sCnt < nTrans; sCnt++)
        for (int rCnt = 0; rCnt < nTrans; rCnt++)
            kMatEig(rCnt,sCnt) = kMat[rCnt+sCnt*nTrans];


    float k0 = 2 * pi * freq / c0;
    float omega = 2*pi*freq;

    float bigPiFact = -std::sqrt(8*pi*k0);


    float mx = 0.5f*(npx-1);
    float my = 0.5f*(npy-1);

    //set up transducer vectors
    std::vector<float> bx(nTrans);
    std::vector<float> by(nTrans);
    std::vector<float> br(nTrans);
	
	getGaps(nTrans, tx, ty, bx.data(), by.data(), br.data());


    Eigen::MatrixXcf aMat;
    Eigen::MatrixXcf steer;
    float smallOffset = dpx*0.01f;

    #pragma omp parallel private(steer, aMat)
    {
        steer.resize(npx,nTrans);
        //steerRec.resize(npx,nRec);
        aMat.resize(npx,nTrans);
        #pragma omp for schedule(dynamic)
        for (int yCnt = 0; yCnt < npy; yCnt++) {
            std::complex<float> * imRow = &(bfImg[yCnt*npx]);
            float yl = (yCnt - my)*dpx + cpy;
            //generate the steering functions for the row
            //loop through transducers

            for (int sCnt = 0; sCnt < nTrans; sCnt++) {
                //take this outside the loop for speed
                float ay = yl-ty[sCnt];
                float ySqFact = ay*ay;


                //get most of the calculations outside inner loop
                float xl = (-mx-1)*dpx + cpx;
                for (int xCnt = 0; xCnt < npx; xCnt++) {
                    xl+=dpx;
                    float ax = xl-tx[sCnt];
                    float r = std::sqrt(ax*ax + ySqFact);
                    float cross=ax*by[sCnt] - ay*bx[sCnt];
                    float angProj = cross/((r+smallOffset)*(r+smallOffset));

                    std::complex<float> steerVal = bigPiFact*std::sqrt(r)*std::complex<float>(std::cos(-k0*r-0.25f*pi),std::sin(-k0*r-0.25f*pi))*angProj;

                    if (nBeam > 0) {
                        float transAng = std::acos( std::fabs(cross)/(r+smallOffset)/br[sCnt] );
                        int beamSel = (int)std::round(std::fabs(transAng)/dThetaBeam);

                        if (beamSel < nBeam) {
                            steer(xCnt,sCnt) = steerVal*(beamVals[beamSel]);
                        } else {
                            steer(xCnt,sCnt) = 0.;
                        }
                    } else {
                        steer(xCnt,sCnt) = steerVal;
                    }


                }
            }
            aMat.noalias() = steer*kMatEig;

            for (int xCnt = 0; xCnt < npx; xCnt++) {
                imRow[xCnt] = aMat.row(xCnt).conjugate().dot(steer.row(xCnt));
            }
        }
    }

    
    
    
}


void beamformDist(std::complex<float> * bfImg,
              int npx, int npy, float dpx, float cpx, float cpy,
              int nSrc, int nRec,
              std::complex<float> * kMat,
              float freq, float c0,
              float * sx, float * sy, float * rx, float * ry,
              float * distS, float * distR,
              int nBeam, float dThetaBeam, std::complex<float> * beamVals) {

    std::cout << "BFDist" << std::endl;

    Eigen::setNbThreads(1);

    Eigen::MatrixXcf kMatEig(nRec,nSrc);

    for (int sCnt = 0; sCnt < nSrc; sCnt++)
        for (int rCnt = 0; rCnt < nRec; rCnt++)
            kMatEig(rCnt,sCnt) = kMat[rCnt+sCnt*nRec];


    float k0 = 2 * pi * freq / c0;
    float omega = 2*pi*freq;

    float bigPiFact = -std::sqrt(8*pi*k0);

    Eigen::MatrixXcf aMat;
    float mx = 0.5f*(npx-1);
    float my = 0.5f*(npy-1);


    //set up transducer vectors
    std::vector<float> bxs(nSrc);
    std::vector<float> bys(nSrc);
    std::vector<float> brs(nSrc);
    std::vector<float> bxr(nRec);
    std::vector<float> byr(nRec);
    std::vector<float> brr(nRec);
	
	getGaps(nSrc, sx, sy, bxs.data(), bys.data(), brs.data());
	getGaps(nRec, rx, ry, bxr.data(), byr.data(), brr.data());

    Eigen::MatrixXcf steerSrc;
    Eigen::MatrixXcf steerRec;
    float smallOffset = dpx*0.01f;

    #pragma omp parallel private(steerSrc, steerRec, aMat)
    {
        steerSrc.resize(npx,nSrc);
        steerRec.resize(npx,nRec);
        aMat.resize(npx,nSrc);
        #pragma omp for schedule(dynamic)
        for (int yCnt = 0; yCnt < npy; yCnt++) {
            std::complex<float> * imRow = &(bfImg[yCnt*npx]);
            float yl = (yCnt - my)*dpx + cpy;
            //generate the steering functions for the row
            for (int sCnt = 0; sCnt < nSrc; sCnt++) {
                float * distRow = &(distS[yCnt*npx+sCnt*npx*npy]);
                //take this outside the loop for speed
                float ay = yl-sy[sCnt];
                float ySqFact = ay*ay;


                //get most of the calculations outside inner loop
                float xl = (-mx-1)*dpx + cpx;
                for (int xCnt = 0; xCnt < npx; xCnt++) {
                    xl+=dpx;
                    float ax = xl-sx[sCnt];
                    float r = std::sqrt(ax*ax + ySqFact);
                    float cross=ax*bys[sCnt] - ay*bxs[sCnt];
                    float angProj = cross/((r+smallOffset)*(r+smallOffset));
                    std::complex<float> steerVal = bigPiFact*std::sqrt(r)*std::complex<float>(std::cos(-k0*r-0.25f*pi-omega*distRow[xCnt]),
                                                                           std::sin(-k0*r-0.25f*pi-omega*distRow[xCnt]))*angProj;

                    if (nBeam > 0) {
                        float transAng = std::acos( std::fabs(cross)/(r+smallOffset)/brs[sCnt] );
                        int beamSel = (int)std::round(std::fabs(transAng)/dThetaBeam);

                        if (beamSel < nBeam) {
                            steerSrc(xCnt,sCnt) = steerVal*(beamVals[beamSel]);
                        } else {
                            steerSrc(xCnt,sCnt) = 0;
                        }
                    } else {
                        steerSrc(xCnt,sCnt) = steerVal;
                    }
                }
            }
            //loop through receivers
            for (int rCnt = 0; rCnt < nRec; rCnt++) {
                float * distRow = &(distR[yCnt*npx+rCnt*npx*npy]);
                //take this outside the loop for speed
                float ay = yl-ry[rCnt];
                float ySqFact = ay*ay;
                //ySqFact = (yl-ry[rCnt])*(yl-ry[rCnt]);


                //get most of the calculations outside inner loop
                float xl = (-mx-1)*dpx + cpx;
                for (int xCnt = 0; xCnt < npx; xCnt++) {
                    xl+=dpx;
                    float ax = xl-rx[rCnt];
                    float r = std::sqrt(ax*ax + ySqFact);
                    float cross=ax*byr[rCnt] - ay*bxr[rCnt];
                    float angProj = cross/((r+smallOffset)*(r+smallOffset));
                    std::complex<float> steerVal = bigPiFact*std::sqrt(r)*std::complex<float>(std::cos(-k0*r-0.25f*pi-omega*distRow[xCnt]),
                                                                           std::sin(-k0*r-0.25f*pi-omega*distRow[xCnt]))*angProj;
                    if (nBeam > 0) {
                        float transAng = std::acos( std::fabs(cross)/(r+smallOffset)/brr[rCnt] );
                        int beamSel = (int)std::round(std::fabs(transAng)/dThetaBeam);
                        if (beamSel < nBeam) {
                            steerRec(xCnt,rCnt) = steerVal*(beamVals[beamSel]);
                        } else {
                            steerRec(xCnt,rCnt) = 0;
                        }
                    } else {
                        steerRec(xCnt,rCnt) = steerVal;
                    }
                }
            }

            aMat.noalias() = steerRec*kMatEig;

            for (int xCnt = 0; xCnt < npx; xCnt++) {
                imRow[xCnt] = aMat.row(xCnt).conjugate().dot(steerSrc.row(xCnt));
            }
        }
    }

    
    
    
    
    
    
}

void beamformDistOverlap(std::complex<float> * bfImg,
              int npx, int npy, float dpx, float cpx, float cpy,
              int nTrans,
              std::complex<float> * kMat,
              float freq, float c0,
              float * tx, float * ty,
              float * dist,
              int nBeam, float dThetaBeam, std::complex<float> * beamVals) {
    std::cout << "BFDistOL" << std::endl;

    Eigen::setNbThreads(1);

    Eigen::MatrixXcf kMatEig(nTrans,nTrans);

    for (int sCnt = 0; sCnt < nTrans; sCnt++)
        for (int rCnt = 0; rCnt < nTrans; rCnt++)
            kMatEig(rCnt,sCnt) = kMat[rCnt+sCnt*nTrans];


    float k0 = 2 * pi * freq / c0;
    float omega = 2*pi*freq;

    float bigPiFact = -std::sqrt(8*pi*k0);

    float mx = 0.5f*(npx-1);
    float my = 0.5f*(npy-1);

    //set up transducer vectors
    std::vector<float> bx(nTrans);
    std::vector<float> by(nTrans);
    std::vector<float> br(nTrans);
	
	getGaps(nTrans, tx, ty, bx.data(), by.data(), br.data());

    Eigen::MatrixXcf steer;
    Eigen::MatrixXcf aMat;
    float smallOffset = dpx*0.01f;

    #pragma omp parallel private(steer, aMat)
    {
        steer.resize(npx,nTrans);
        aMat.resize(npx,nTrans);
        #pragma omp for schedule(dynamic)
        for (int yCnt = 0; yCnt < npy; yCnt++) {
            std::complex<float> * imRow = &(bfImg[yCnt*npx]);
            float yl = (yCnt - my)*dpx + cpy;
            //generate the steering functions for the row
            //loop through transducers
            for (int sCnt = 0; sCnt < nTrans; sCnt++) {
                float * distRow = &(dist[yCnt*npx+sCnt*npx*npy]);
                //take this outside the loop for speed
                float ay = yl-ty[sCnt];
                float ySqFact = ay*ay;


                //get most of the calculations outside inner loop
                float xl = (-mx-1)*dpx + cpx;
                for (int xCnt = 0; xCnt < npx; xCnt++) {
                    xl+=dpx;
                    float ax = xl-tx[sCnt];
                    float r = std::sqrt(ax*ax + ySqFact);
                    float cross=ax*by[sCnt] - ay*bx[sCnt];
                    float angProj = cross/((r+smallOffset)*(r+smallOffset));
                    std::complex<float> steerVal = bigPiFact*std::sqrt(r)*std::complex<float>(std::cos(-k0*r-0.25f*pi-omega*distRow[xCnt]),
                                                                           std::sin(-k0*r-0.25f*pi-omega*distRow[xCnt]))*angProj;
                    if (nBeam > 0) {
                        float transAng = std::acos( std::fabs(cross)/(r+smallOffset)/br[sCnt] );
                        int beamSel = (int)std::round(std::fabs(transAng)/dThetaBeam);

                        if (beamSel < nBeam) {
                            steer(xCnt,sCnt) = steerVal*(beamVals[beamSel]);
                        } else {
                            steer(xCnt,sCnt) = 0.;
                        }
                    } else {
                        steer(xCnt,sCnt) = steerVal;
                    }
                }
            }
            aMat.noalias() = steer*kMatEig;

            for (int xCnt = 0; xCnt < npx; xCnt++) {
                imRow[xCnt] = aMat.row(xCnt).conjugate().dot(steer.row(xCnt));
            }
        }
    }

    
    
    
}

}  // namespace harbut::beamforming
