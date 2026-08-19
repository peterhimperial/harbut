function [E, nu] = elasticConstants(cl, cs, rho)
%ELASTICCONSTANTS Convert isotropic bulk wave speeds to E and nu.
%
% [E, nu] = harbut.guidedWave.elasticConstants(cl, cs, rho)

    [cl, cs] = harbut.guidedWave.elasticWaveSpeeds('cl', cl, 'cs', cs, 'rho', rho);
    rho = double(rho);
    nu = (cl^2 - 2*cs^2) / (2*(cl^2 - cs^2));
    E = 2*rho*cs^2*(1+nu);
end
