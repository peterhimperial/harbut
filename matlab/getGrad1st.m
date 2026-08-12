function [ costFn, grad ] = getGrad1st( field, dx )
%getGrad1st - calculate least squares cost function and its gradient for smoothing 1st order spatial derivatives of a field. Used in image regularisation.
%
%[ costFn, grad ] = getGrad1st( field, dx )
%
%field - the field to differentiate
%dx - grid spacing
%costFn - the cost function
%grad - the gradient
%
% Written by P. Huthwaite, September 2011
    [npx, npy] = size(field);
    
    [ dfdx, dfdy ] = derivativeCalcs1st( field, dx );

    costFn = sum(sum(dfdx(1:end-1,:).^2)) + sum(sum(dfdy(:,1:end-1).^2));
    
    grad = zeros(npx,npy);
    for xCnt = 2:npx
        for yCnt = 2:npy
            grad(xCnt, yCnt) = -(2*dfdx(xCnt-1,yCnt)*-1/dx + 2*dfdx(xCnt,yCnt)*1/dx ...
               + 2*dfdy(xCnt,yCnt-1)*-1/dx + 2*dfdy(xCnt,yCnt)*1/dx);
        end
    end
end

