#include "mex.h"

#include <iostream>
#include <Eigen/Core>
#include <complex>

#include <vector>

const float pi = 3.141592653589793f;

using namespace Eigen;
using namespace std;

class errData;

class errData {
public:
    errData(string msgIdSet, string msgTxtSet);
    errData(const char * msgIdSet, const char * msgTxtSet);
    string msgId;
    string msgTxt;
    void toMex();
};

errData::errData(string msgIdSet, string msgTxtSet) {
    msgId.assign(msgIdSet);
    msgTxt.assign(msgTxtSet);
}
errData::errData(const char * msgIdSet, const char * msgTxtSet) {
    msgId.assign(msgIdSet);
    msgTxt.assign(msgTxtSet);
}

void errData::toMex() {
    mexErrMsgIdAndTxt((string("beamformingCpp:")+msgId).c_str(),
                      msgTxt.c_str());
}

void getGaps(int nTrans, float * tx, float * ty, float * bx, float * by, float * br) {
	
    float totGap = 0;
    vector <float> gaps(nTrans,0);
    vector <float> diffx(nTrans,0);
    vector <float> diffy(nTrans,0);
    for (int cnt = 0; cnt < nTrans; cnt++) {
        int pCnt = (cnt - 1 + nTrans)%nTrans;
        diffx[cnt] = tx[cnt]-tx[pCnt];
        diffy[cnt] = ty[cnt]-ty[pCnt];

        gaps[cnt] = sqrt(diffx[cnt]*diffx[cnt]+diffy[cnt]*diffy[cnt]);
        totGap += gaps[cnt];
    }
    float meanGap = totGap/nTrans;

    vector <float> preDiffx(nTrans,0);
    vector <float> preDiffy(nTrans,0);
    vector <float> postDiffx(nTrans,0);
    vector <float> postDiffy(nTrans,0);

    for (int cnt = 0; cnt < nTrans; cnt++) {
        int nCnt = (cnt + 1)%nTrans;
        if (gaps[cnt] > meanGap*10) {
            //cout << "Gap found " << cnt  << endl;
            if (gaps[nCnt] > meanGap*10) {
                //should throw error here - two adjacent large gaps
                //cout << "Error" << endl;
                throw errData("arrayDefn","Adjacent large gaps found in array");
            }
            preDiffx[cnt] = diffx[nCnt];
            preDiffy[cnt] = diffy[nCnt];
        } else {
            //cout << "No gap found " << cnt  << endl;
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
        br[cnt] = sqrt(bx[cnt]*bx[cnt] + by[cnt]*by[cnt]);

        //cout << cnt << endl;

        //cout << cnt << ": " << tx[cnt] << ", " << ty[cnt] << " - " << bx[cnt] << ", " << by[cnt] << "   " << br[cnt] << endl;
        //cout << preDiffx[cnt] << "  " << postDiffy[cnt] << endl;
    }
}


void beamform(complex<float> * bfImg,
              int npx, int npy, float dpx, float cpx, float cpy,
              int nSrc, int nRec,
              complex<float> * kMat,
              float freq, float c0,
              float * sx, float * sy, float * rx, float * ry,
              int nBeam = -1, float dThetaBeam = 0.0, complex<float> * beamVals = 0);

void beamformOverlap(complex<float> * bfImg,
              int npx, int npy, float dpx, float cpx, float cpy,
              int nTrans,
              complex<float> * kMat,
              float freq, float c0,
              float * tx, float * ty,
              int nBeam = -1, float dThetaBeam = 0.0, complex<float> * beamVals = 0);

void beamformDist(complex<float> * bfImg,
              int npx, int npy, float dpx, float cpx, float cpy,
              int nSrc, int nRec,
              complex<float> * kMat,
              float freq, float c0,
              float * sx, float * sy, float * rx, float * ry,
              float * distS, float * distR,
              int nBeam = -1, float dThetaBeam = 0.0, complex<float> * beamVals = 0);

void beamformDistOverlap(complex<float> * bfImg,
              int npx, int npy, float dpx, float cpx, float cpy,
              int nTrans,
              complex<float> * kMat,
              float freq, float c0,
              float * tx, float * ty,
              float * dist,
              int nBeam = -1, float dThetaBeam = 0.0, complex<float> * beamVals = 0);

void mexFunction( int nlhs, mxArray *plhs[],
                  int nrhs, const mxArray *prhs[] ) {
    complex<float> * kMat = 0;

    float * sx = 0;
    float * sy = 0;
    float * rx = 0;
    float * ry = 0;

    complex<float> * bfImg = 0;

    try {

    /* Check for proper number of arguments. */
    if(nrhs!=14 && nrhs!=15 && nrhs!=16) {
    mexErrMsgIdAndTxt( "MATLAB:beamformingCpp:invalidNumInputs",
        "14 to 16 inputs required.");
    } else if(nlhs>1) {
    mexErrMsgIdAndTxt( "MATLAB:beamformingCpp:maxlhs",
        "Too many output arguments.");
    }


    double *kMatrD,*kMatiD,freq, c0;
    kMatrD = mxGetPr(prhs[0]);
    kMatiD = mxGetPi(prhs[0]);
    freq = *(mxGetPr(prhs[1]));
    c0 = *(mxGetPr(prhs[2]));

    double *sxD, *syD, *rxD, *ryD;
    sxD = mxGetPr(prhs[3]);
    syD = mxGetPr(prhs[4]);
    rxD = mxGetPr(prhs[5]);
    ryD = mxGetPr(prhs[6]);

    int npx, npy;
    double cpx, cpy, dpx;
    npx = (int)*(mxGetPr(prhs[7]));
    npy = (int)*(mxGetPr(prhs[8]));
    dpx = *(mxGetPr(prhs[9]));
    cpx = *(mxGetPr(prhs[10]));
    cpy = *(mxGetPr(prhs[11]));

    double * beamValsRD, *beamValsID;
    complex <float> * beamVals;

    int nBeamVals = (int)mxGetN(prhs[12]) * mxGetM(prhs[12]);
    double dTheta = *(mxGetPr(prhs[13]));
    if (nBeamVals <= 0 || dTheta <= 0) {
        beamVals = 0;
        dTheta = 0;
        nBeamVals = -1;
    } else {
        beamValsRD = mxGetPr(prhs[12]);
        beamValsID = mxGetPi(prhs[12]);

        beamVals = new complex <float> [nBeamVals];
        if (beamValsID)
            for (int cnt = 0; cnt < nBeamVals; cnt++)
                beamVals[cnt] = complex<float>((float)beamValsRD[cnt],(float)beamValsID[cnt]);
        else
            for (int cnt = 0; cnt < nBeamVals; cnt++)
                beamVals[cnt] = (float)beamValsRD[cnt];


    }


    int nSrc = (int)mxGetN(prhs[0]); //number of columns
    int nRec = (int)mxGetM(prhs[0]); //number of rows

    kMat = new complex<float>[nSrc*nRec];

    for (int cnt = 0; cnt< nSrc*nRec; cnt++) {
        if (kMatrD[cnt] == kMatrD[cnt] && kMatiD[cnt] == kMatiD[cnt]) { //if not a nan
            kMat[cnt] = complex<float>((float)kMatrD[cnt],(float)kMatiD[cnt]);
        } else {
            kMat[cnt] = complex<float>((float)0.,(float)0.);
        }
    }


    sx = new float[nSrc];
    for (int cnt = 0; cnt < nSrc; cnt++)
        sx[cnt] = (float)sxD[cnt];

    sy = new float[nSrc];
    for (int cnt = 0; cnt < nSrc; cnt++)
        sy[cnt] = (float)syD[cnt];

    rx = new float[nRec];
    for (int cnt = 0; cnt < nRec; cnt++)
        rx[cnt] = (float)rxD[cnt];

    ry = new float[nRec];
    for (int cnt = 0; cnt < nRec; cnt++)
        ry[cnt] = (float)ryD[cnt];



    bfImg = new complex<float>[npx*npy];

    float lambda = (float)(c0/freq);

    float maxError = (float)(lambda*1e-4); //shouldn't make any difference to steering fns

    //check for overlaps
    bool overlap = true;
    if (nSrc == nRec) {
        for (int cnt = 0; cnt < nSrc; cnt++) {
            if ( fabs(sx[cnt] - rx[cnt]) > maxError ||
                 fabs(sy[cnt] - ry[cnt]) > maxError ) {
                overlap = false;
                break;
            }
        }
    } else
        overlap = false;
//    cout << "Overlap: " << overlap << endl;
//    cout << nSrc << "," << nRec << endl;

    if (nrhs==14) {
        if (overlap) {
            beamformOverlap(bfImg, npx, npy, (float)dpx, (float)cpx, (float)cpy,
                          nSrc,
                          kMat, (float)freq, (float)c0,
                          sx, sy,
                          nBeamVals, (float)dTheta, beamVals);
        } else {
            beamform(bfImg, npx, npy, (float)dpx, (float)cpx, (float)cpy,
                          nSrc, nRec,
                          kMat, (float)freq, (float)c0,
                          sx, sy, rx, ry,
                          nBeamVals, (float)dTheta, beamVals);
        }
    } else {

        if (overlap) {
            //check sizes
            const long unsigned int * srcSize = mxGetDimensions(prhs[14]);
            if (srcSize[0] != npx || srcSize[1] != npy || srcSize[2] != nSrc) {
                mexErrMsgIdAndTxt( "MATLAB:beomformingCpp:distWrongSize",
                    "Distortion field has wrong size");
            }

            double *corrD;
            corrD = mxGetPr(prhs[14]);

            float *corr;
            corr = new float [npx*npy*nSrc];

            for (int cnt = 0; cnt < npx*npy*nSrc; cnt++) {
                corr[cnt] = (float)corrD[cnt];
            }


            beamformDistOverlap(bfImg, npx, npy, (float)dpx, (float)cpx, (float)cpy,
                          nSrc,
                          kMat, (float)freq, (float)c0,
                          sx, sy,
                          corr,
                          nBeamVals,(float)dTheta,beamVals);

            delete [] corr;
        } else {
            if (nrhs!=16) {
                mexErrMsgIdAndTxt( "MATLAB:beomformingCpp:invalidNumInputs",
                    "16 arguments needed with no transducer overlap");
            }

            //check sizes
            const long unsigned int * srcSize = mxGetDimensions(prhs[14]);
            if (srcSize[0] != npx || srcSize[1] != npy || srcSize[2] != nSrc) {
				//cout << srcSize[0] << "," << npx << endl;
				//cout << srcSize[1] << "," <<  npy << endl;
				//cout << srcSize[2] << "," << nSrc << endl;
                mexErrMsgIdAndTxt( "MATLAB:beomformingCpp:distWrongSize",
                    "Source distortion field has wrong size");
            }
            const long unsigned int * recSize = mxGetDimensions(prhs[15]);
            if (recSize[0] != npx || recSize[1] != npy || recSize[2] != nRec) {
                mexErrMsgIdAndTxt( "MATLAB:beomformingCpp:distWrongSize",
                    "Receiver distortion field has wrong size");
            }

            double *corrSrcD, *corrRecD;
            corrSrcD = mxGetPr(prhs[14]);
            corrRecD = mxGetPr(prhs[15]);


            float *corrSrc, *corrRec;
            corrSrc = new float [npx*npy*nSrc];

            for (int cnt = 0; cnt < npx*npy*nSrc; cnt++) {
                corrSrc[cnt] = (float)corrSrcD[cnt];
            }

            corrRec = new float [npx*npy*nRec];
            for (int cnt = 0; cnt < npx*npy*nRec; cnt++) {
                corrRec[cnt] = (float)corrRecD[cnt];
            }

            beamformDist(bfImg, npx, npy, (float)dpx, (float)cpx, (float)cpy,
                          nSrc, nRec,
                          kMat, (float)freq, (float)c0,
                          sx, sy, rx, ry,
                         corrSrc, corrRec,
                         nBeamVals,(float)dTheta,beamVals);

            delete [] corrSrc;
            delete [] corrRec;
        }
    }

    if (beamVals)
        delete [] beamVals;

    double *imgOutr,*imgOuti;
    // Create matrix for the return argument.
    plhs[0] = mxCreateDoubleMatrix((mwSize)npx, (mwSize)npy, mxCOMPLEX);
    imgOutr = mxGetPr(plhs[0]);
    imgOuti = mxGetPi(plhs[0]);

    for (int cnt = 0; cnt < npx*npy; cnt++) {
        imgOutr[cnt] = bfImg[cnt].real();
        imgOuti[cnt] = bfImg[cnt].imag();
    }

    //copy BF img to imgOut


    if (kMat) delete [] kMat;
    if (bfImg) delete [] bfImg;
    if (sx) delete [] sx;
    if (sy) delete [] sy;
    if (rx) delete [] rx;
    if (ry) delete [] ry;

    } catch (errData err) {
        if (kMat) delete [] kMat;
        if (bfImg) delete [] bfImg;
        if (sx) delete [] sx;
        if (sy) delete [] sy;
        if (rx) delete [] rx;
        if (ry) delete [] ry;

        err.toMex();
    }

}

void beamform(complex<float> * bfImg,
              int npx, int npy, float dpx, float cpx, float cpy,
              int nSrc, int nRec,
              complex<float> * kMat,
              float freq, float c0,
              float * sx, float * sy, float * rx, float * ry,
              int nBeam, float dThetaBeam, complex<float> * beamVals) {

    //cout << "BF" << endl;

    Eigen::setNbThreads(1);

    MatrixXcf kMatEig(nRec,nSrc);

    for (int sCnt = 0; sCnt < nSrc; sCnt++)
        for (int rCnt = 0; rCnt < nRec; rCnt++)
            kMatEig(rCnt,sCnt) = kMat[rCnt+sCnt*nRec];


    float k0 = 2 * pi * freq / c0;
    float omega = 2*pi*freq;

    float bigPiFact = -sqrt(8*pi*k0);

    MatrixXcf aMat;
    float mx = 0.5f*(npx-1);
    float my = 0.5f*(npy-1);

    //set up transducer vectors
    float * bxs = new float[nSrc];
    float * bys = new float[nSrc];
    float * brs = new float[nSrc];
    float * bxr = new float[nRec];
    float * byr = new float[nRec];
    float * brr = new float[nRec];

    getGaps(nSrc, &(sx[0]), &(sy[0]), &(bxs[0]), &(bys[0]), &(brs[0]));
    getGaps(nRec, &(rx[0]), &(ry[0]), &(bxr[0]), &(byr[0]), &(brr[0]));



    MatrixXcf steerSrc;
    MatrixXcf steerRec;
    float smallOffset = dpx*0.01f;

    #pragma omp parallel private(steerSrc, steerRec, aMat)
    {
        steerSrc.resize(npx,nSrc);
        steerRec.resize(npx,nRec);
        aMat.resize(npx,nSrc);
        #pragma omp for schedule(dynamic)
        for (int yCnt = 0; yCnt < npy; yCnt++) {
            complex<float> * imRow = &(bfImg[yCnt*npx]);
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
                    float r = sqrt(ax*ax + ySqFact);
                    float cross=ax*bys[sCnt] - ay*bxs[sCnt];
                    float angProj = cross/((r+smallOffset)*(r+smallOffset));


                    complex<float> steerVal = bigPiFact*sqrt(r)*complex<float>(cos(-k0*r-0.25f*pi),sin(-k0*r-0.25f*pi))*angProj;

                    if (nBeam > 0) {
                        float transAng = acos( fabs(cross)/(r+smallOffset)/brs[sCnt] );
                        int beamSel = (int)round(fabs(transAng)/dThetaBeam);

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
                    float r = sqrt(ax*ax + ySqFact);
                    float cross=ax*byr[rCnt] - ay*bxr[rCnt];
                    float angProj = cross/((r+smallOffset)*(r+smallOffset));

                    float transAng = acos( fabs(cross)/(r+smallOffset)/brr[rCnt] );
                    int beamSel = (int)round(fabs(transAng)/dThetaBeam);

                    complex <float> steerVal = bigPiFact*sqrt(r)*complex<float>(cos(-k0*r-0.25f*pi),sin(-k0*r-0.25f*pi))*angProj;

                    if (nBeam > 0) {
                        float transAng = acos( fabs(cross)/(r+smallOffset)/brr[rCnt] );
                        int beamSel = (int)round(fabs(transAng)/dThetaBeam);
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

    delete [] bxr;
    delete [] byr;
    delete [] brr;
    delete [] bxs;
    delete [] bys;
    delete [] brs;
}



void beamformOverlap(complex<float> * bfImg,
              int npx, int npy, float dpx, float cpx, float cpy,
              int nTrans,
              complex<float> * kMat,
              float freq, float c0,
              float * tx, float * ty,
              int nBeam, float dThetaBeam, complex<float> * beamVals) {

    cout << "BFOL" << endl;

    Eigen::setNbThreads(1);

    MatrixXcf kMatEig(nTrans,nTrans);

    for (int sCnt = 0; sCnt < nTrans; sCnt++)
        for (int rCnt = 0; rCnt < nTrans; rCnt++)
            kMatEig(rCnt,sCnt) = kMat[rCnt+sCnt*nTrans];


    float k0 = 2 * pi * freq / c0;
    float omega = 2*pi*freq;

    float bigPiFact = -sqrt(8*pi*k0);


    float mx = 0.5f*(npx-1);
    float my = 0.5f*(npy-1);

    //set up transducer vectors
    float * bx = new float[nTrans];
    float * by = new float[nTrans];
    float * br = new float[nTrans];
	
	getGaps(nTrans, &(tx[0]), &(ty[0]), &(bx[0]), &(by[0]), &(br[0]));


    MatrixXcf aMat;
    MatrixXcf steer;
    float smallOffset = dpx*0.01f;

    #pragma omp parallel private(steer, aMat)
    {
        steer.resize(npx,nTrans);
        //steerRec.resize(npx,nRec);
        aMat.resize(npx,nTrans);
        #pragma omp for schedule(dynamic)
        for (int yCnt = 0; yCnt < npy; yCnt++) {
            complex<float> * imRow = &(bfImg[yCnt*npx]);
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
                    float r = sqrt(ax*ax + ySqFact);
                    float cross=ax*by[sCnt] - ay*bx[sCnt];
                    float angProj = cross/((r+smallOffset)*(r+smallOffset));

                    complex <float> steerVal = bigPiFact*sqrt(r)*complex<float>(cos(-k0*r-0.25f*pi),sin(-k0*r-0.25f*pi))*angProj;

                    if (nBeam > 0) {
                        float transAng = acos( fabs(cross)/(r+smallOffset)/br[sCnt] );
                        int beamSel = (int)round(fabs(transAng)/dThetaBeam);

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

    delete [] bx;
    delete [] by;
    delete [] br;
}


void beamformDist(complex<float> * bfImg,
              int npx, int npy, float dpx, float cpx, float cpy,
              int nSrc, int nRec,
              complex<float> * kMat,
              float freq, float c0,
              float * sx, float * sy, float * rx, float * ry,
              float * distS, float * distR,
              int nBeam, float dThetaBeam, complex<float> * beamVals) {

    cout << "BFDist" << endl;

    Eigen::setNbThreads(1);

    MatrixXcf kMatEig(nRec,nSrc);

    for (int sCnt = 0; sCnt < nSrc; sCnt++)
        for (int rCnt = 0; rCnt < nRec; rCnt++)
            kMatEig(rCnt,sCnt) = kMat[rCnt+sCnt*nRec];


    float k0 = 2 * pi * freq / c0;
    float omega = 2*pi*freq;

    float bigPiFact = -sqrt(8*pi*k0);

    MatrixXcf aMat;
    float mx = 0.5f*(npx-1);
    float my = 0.5f*(npy-1);


    //set up transducer vectors
    float * bxs = new float[nSrc];
    float * bys = new float[nSrc];
    float * brs = new float[nSrc];
    float * bxr = new float[nRec];
    float * byr = new float[nRec];
    float * brr = new float[nRec];
	
	getGaps(nSrc, &(sx[0]), &(sy[0]), &(bxs[0]), &(bys[0]), &(brs[0]));
	getGaps(nRec, &(rx[0]), &(ry[0]), &(bxr[0]), &(byr[0]), &(brr[0]));

    MatrixXcf steerSrc;
    MatrixXcf steerRec;
    float smallOffset = dpx*0.01f;

    #pragma omp parallel private(steerSrc, steerRec, aMat)
    {
        steerSrc.resize(npx,nSrc);
        steerRec.resize(npx,nRec);
        aMat.resize(npx,nSrc);
        #pragma omp for schedule(dynamic)
        for (int yCnt = 0; yCnt < npy; yCnt++) {
            complex<float> * imRow = &(bfImg[yCnt*npx]);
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
                    float r = sqrt(ax*ax + ySqFact);
                    float cross=ax*bys[sCnt] - ay*bxs[sCnt];
                    float angProj = cross/((r+smallOffset)*(r+smallOffset));
                    complex <float> steerVal = bigPiFact*sqrt(r)*complex<float>(cos(-k0*r-0.25f*pi-omega*distRow[xCnt]),
                                                                           sin(-k0*r-0.25f*pi-omega*distRow[xCnt]))*angProj;

                    if (nBeam > 0) {
                        float transAng = acos( fabs(cross)/(r+smallOffset)/brs[sCnt] );
                        int beamSel = (int)round(fabs(transAng)/dThetaBeam);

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
                    float r = sqrt(ax*ax + ySqFact);
                    float cross=ax*byr[rCnt] - ay*bxr[rCnt];
                    float angProj = cross/((r+smallOffset)*(r+smallOffset));
                    complex <float> steerVal = bigPiFact*sqrt(r)*complex<float>(cos(-k0*r-0.25f*pi-omega*distRow[xCnt]),
                                                                           sin(-k0*r-0.25f*pi-omega*distRow[xCnt]))*angProj;
                    if (nBeam > 0) {
                        float transAng = acos( fabs(cross)/(r+smallOffset)/brr[rCnt] );
                        int beamSel = (int)round(fabs(transAng)/dThetaBeam);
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

    delete [] bxr;
    delete [] byr;
    delete [] brr;
    delete [] bxs;
    delete [] bys;
    delete [] brs;
}

void beamformDistOverlap(complex<float> * bfImg,
              int npx, int npy, float dpx, float cpx, float cpy,
              int nTrans,
              complex<float> * kMat,
              float freq, float c0,
              float * tx, float * ty,
              float * dist,
              int nBeam, float dThetaBeam, complex<float> * beamVals) {
    cout << "BFDistOL" << endl;

    Eigen::setNbThreads(1);

    MatrixXcf kMatEig(nTrans,nTrans);

    for (int sCnt = 0; sCnt < nTrans; sCnt++)
        for (int rCnt = 0; rCnt < nTrans; rCnt++)
            kMatEig(rCnt,sCnt) = kMat[rCnt+sCnt*nTrans];


    float k0 = 2 * pi * freq / c0;
    float omega = 2*pi*freq;

    float bigPiFact = -sqrt(8*pi*k0);

    float mx = 0.5f*(npx-1);
    float my = 0.5f*(npy-1);

    //set up transducer vectors
    float * bx = new float[nTrans];
    float * by = new float[nTrans];
    float * br = new float[nTrans];
	
	getGaps(nTrans, &(tx[0]), &(ty[0]), &(bx[0]), &(by[0]), &(br[0]));

    MatrixXcf steer;
    MatrixXcf aMat;
    float smallOffset = dpx*0.01f;

    #pragma omp parallel private(steer, aMat)
    {
        steer.resize(npx,nTrans);
        aMat.resize(npx,nTrans);
        #pragma omp for schedule(dynamic)
        for (int yCnt = 0; yCnt < npy; yCnt++) {
            complex<float> * imRow = &(bfImg[yCnt*npx]);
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
                    float r = sqrt(ax*ax + ySqFact);
                    float cross=ax*by[sCnt] - ay*bx[sCnt];
                    float angProj = cross/((r+smallOffset)*(r+smallOffset));
                    complex <float> steerVal = bigPiFact*sqrt(r)*complex<float>(cos(-k0*r-0.25f*pi-omega*distRow[xCnt]),
                                                                           sin(-k0*r-0.25f*pi-omega*distRow[xCnt]))*angProj;
                    if (nBeam > 0) {
                        float transAng = acos( fabs(cross)/(r+smallOffset)/br[sCnt] );
                        int beamSel = (int)round(fabs(transAng)/dThetaBeam);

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

    delete [] bx;
    delete [] by;
    delete [] br;
}
