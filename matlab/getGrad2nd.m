function [ costFn, grad ] = getGrad2nd( field, dx )
%getGrad2nd - calculate least squares cost function and its gradient for smoothing 2nd order spatial derivatives of a field. Used in image regularisation.
%
%[ costFn, grad ] = getGrad2nd( field, dx )
%
%field - the field to differentiate
%dx - grid spacing
%costFn - the cost function
%grad - the gradient
%
% Written by P. Huthwaite, September 2011
    [npx, npy] = size(field);
    
    [ d2fdx2, d2fdy2, d2fdxdy ] = derivativeCalcs2nd( field, dx );

    costFn = sum(sum(d2fdx2(2:end-1,2:end-1).^2 + d2fdy2(2:end-1,2:end-1).^2 + d2fdxdy(2:end-1,2:end-1).^2 ));
    
    grad = zeros(npx,npy);
    for xCnt = 2:npx-1
        for yCnt = 2:npy-1
            grad(xCnt, yCnt) = 1/dx.^2*(2*(d2fdx2(xCnt-1,yCnt) + -2*d2fdx2(xCnt,yCnt) + d2fdx2(xCnt+1,yCnt)) + ...
                2*(d2fdy2(xCnt,yCnt-1) + -2*d2fdy2(xCnt,yCnt) + d2fdy2(xCnt,yCnt-1)) + ...
                4 * (d2fdxdy(xCnt-1,yCnt-1)*-1 + d2fdxdy(xCnt+1,yCnt+1)*-1 + d2fdxdy(xCnt-1,yCnt+1)*1 + d2fdxdy(xCnt+1,yCnt-1)*1 ));
        end
    end
end

