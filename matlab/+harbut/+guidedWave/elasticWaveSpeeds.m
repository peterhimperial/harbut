function [cl, cs] = elasticWaveSpeeds(varargin)
%ELASTICWAVESPEEDS Bulk isotropic longitudinal and shear-wave speeds.
%
% [cl, cs] = harbut.guidedWave.elasticWaveSpeeds('E', E, 'nu', nu, 'rho', rho)
% [cl, cs] = harbut.guidedWave.elasticWaveSpeeds('cl', cl, 'cs', cs, 'rho', rho)
%
% Specify either E/nu/rho or cl/cs/rho. The latter form validates and
% returns bulk wave speeds already supplied by the caller.

    p = inputParser;
    addParameter(p, 'E', []);
    addParameter(p, 'nu', []);
    addParameter(p, 'rho', []);
    addParameter(p, 'cl', []);
    addParameter(p, 'cs', []);
    parse(p, varargin{:});
    values = p.Results;

    usingModuli = ~isempty(values.E) || ~isempty(values.nu);
    usingSpeeds = ~isempty(values.cl) || ~isempty(values.cs);
    if usingModuli && usingSpeeds
        error('harbut:guidedWave:mixedMaterial', ...
            'Specify either E/nu/rho or cl/cs/rho, not both.');
    end
    validateattributes(values.rho, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'positive'}, mfilename, 'rho');

    if usingModuli
        if isempty(values.E) || isempty(values.nu)
            error('harbut:guidedWave:incompleteMaterial', ...
                'E, nu and rho must be supplied together.');
        end
        validateattributes(values.E, {'numeric'}, ...
            {'scalar', 'real', 'finite', 'positive'}, mfilename, 'E');
        validateattributes(values.nu, {'numeric'}, ...
            {'scalar', 'real', 'finite', '>', -1, '<', 0.5}, mfilename, 'nu');
        E = double(values.E);
        nu = double(values.nu);
        rho = double(values.rho);
        cl = sqrt(E*(1-nu) / (rho*(1+nu)*(1-2*nu)));
        cs = sqrt(E / (2*rho*(1+nu)));
        return
    end

    if ~usingSpeeds || isempty(values.cl) || isempty(values.cs)
        error('harbut:guidedWave:missingMaterial', ...
            'Specify either E/nu/rho or cl/cs/rho.');
    end
    validateattributes(values.cl, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'positive'}, mfilename, 'cl');
    validateattributes(values.cs, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'positive'}, mfilename, 'cs');
    cl = double(values.cl);
    cs = double(values.cs);
    if cl^2 <= 4/3*cs^2
        error('harbut:guidedWave:unstableMaterial', ...
            'cl and cs do not describe a stable isotropic material.');
    end
end
