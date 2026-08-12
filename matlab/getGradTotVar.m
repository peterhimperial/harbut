function [ costFn, grad ] = getGradTotVar( field )
%getGrad1st - calculate least squares cost function and its gradient for smoothing 1st order spatial derivatives of a field. Used in image regularisation.
%
%[ costFn, grad ] = getGradTotVar( field )
%
%field - the field to differentiate
%costFn - the cost function
%grad - the gradient
%
% Written by P. Huthwaite, September 2011

    [npx, npy] = size(field);
    field0 = field(1,1);
    isBg = double(field == field0);
    
    
    g = zeros(npx,npy);
    g(2:npx,2:npy) = (field(2:npx,2:npy) - field(1:npx-1,2:npy)).^2 +...
        (field(2:npx,2:npy) - field(2:npx,1:npy-1)).^2;
    
    costFn = sum(sum( sqrt(g) ));

    grad = zeros(npx,npy);
    for xCnt = 2:npx-1
        for yCnt = 2:npy-1
            if g(xCnt,yCnt) ~= 0 
                grad(xCnt, yCnt) = grad(xCnt,yCnt) + g(xCnt,yCnt) ^ (-1/2) * (2*field(xCnt,yCnt) - field(xCnt-1,yCnt) - field(xCnt,yCnt-1));
            end
            if g(xCnt+1,yCnt) ~= 0 
                grad(xCnt, yCnt) = grad(xCnt, yCnt) + g(xCnt+1,yCnt) ^ (-1/2)* -(field(xCnt+1,yCnt) - field(xCnt,yCnt));
            end
            if g(xCnt,yCnt+1) ~= 0
                grad(xCnt, yCnt) = grad(xCnt, yCnt) + g(xCnt,yCnt+1) ^ (-1/2)* -(field(xCnt,yCnt+1) - field(xCnt,yCnt));
            end
        end
    end
end

