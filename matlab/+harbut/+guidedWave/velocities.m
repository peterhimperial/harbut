function [cp, cg] = velocities(frequency, thickness, mode, varargin)
%VELOCITIES Phase and group velocity in an isotropic traction-free plate.
%
% [cp, cg] = harbut.guidedWave.velocities(frequency, thickness, mode, ...
%     'E', E, 'nu', nu, 'rho', rho)
% [cp, cg] = harbut.guidedWave.velocities(frequency, thickness, mode, ...
%     'cl', cl, 'cs', cs, 'rho', rho)
%
% frequency and thickness may be scalars or same-sized arrays; a scalar is
% expanded to match the other input. Full plate thickness is used.
%
% Supported modes are A0 and S0, plus SH0, SH1, SH2, ... . Higher-order
% Lamb modes are intentionally not tracked by this lightweight solver.
% SH modes below cutoff return NaN.

    [family, order] = parseMode(mode);
    [cl, cs] = harbut.guidedWave.elasticWaveSpeeds(varargin{:});
    [frequency, thickness] = broadcastInputs(frequency, thickness);

    cp = zeros(size(frequency));
    cg = zeros(size(frequency));
    for index = 1:numel(frequency)
        f = frequency(index);
        d = thickness(index);
        if strcmp(family, 'SH')
            [cp(index), cg(index)] = shVelocities(f, d, order, cs);
        else
            [cp(index), cg(index)] = lambVelocities(f, d, family, cl, cs);
        end
    end
end


function [family, order] = parseMode(mode)
    text = upper(char(string(mode)));
    token = regexp(text, '^(A|S|SH)(\d+)$', 'tokens', 'once');
    if isempty(token)
        error('harbut:guidedWave:invalidMode', ...
            'Mode must look like A0, S0, SH0 or SH1.');
    end
    family = token{1};
    order = str2double(token{2});
    if (strcmp(family, 'A') || strcmp(family, 'S')) && order ~= 0
        error('harbut:guidedWave:unsupportedLambMode', ...
            'This solver currently supports Lamb modes A0 and S0 only.');
    end
end


function [frequency, thickness] = broadcastInputs(frequency, thickness)
    validateattributes(frequency, {'numeric'}, {'real', 'finite', 'positive'});
    validateattributes(thickness, {'numeric'}, {'real', 'finite', 'positive'});
    frequency = double(frequency);
    thickness = double(thickness);
    if isscalar(frequency)
        frequency = frequency + zeros(size(thickness));
    elseif isscalar(thickness)
        thickness = thickness + zeros(size(frequency));
    elseif ~isequal(size(frequency), size(thickness))
        error('harbut:guidedWave:inputSize', ...
            'frequency and thickness must be scalars or have the same size.');
    end
end


function [cp, cg] = lambVelocities(frequency, thickness, family, cl, cs)
    fd = frequency*thickness;
    cp = lambPhaseVelocity(fd, family, cl, cs);
    delta = min(max(1e-4*fd, 1e-8), 0.25*fd);
    cpMinus = lambPhaseVelocity(fd-delta, family, cl, cs);
    cpPlus = lambPhaseVelocity(fd+delta, family, cl, cs);
    dcpDfd = (cpPlus-cpMinus)/(2*delta);
    cg = cp/(1 - fd*dcpDfd/cp);
end


function [cp, cg] = shVelocities(frequency, thickness, order, cs)
    if order == 0
        cp = cs;
        cg = cs;
        return
    end
    cutoff = order*cs/(2*thickness);
    if frequency <= cutoff
        cp = NaN;
        cg = NaN;
        return
    end
    factor = sqrt(1-(cutoff/frequency)^2);
    cp = cs/factor;
    cg = cs*factor;
end


function cp = lambPhaseVelocity(fd, family, cl, cs)
    nu = (cl^2 - 2*cs^2)/(2*(cl^2-cs^2));
    EOverRho = 2*cs^2*(1+nu);
    thinEstimate = sqrt(2*pi*fd*sqrt(EOverRho/(12*(1-nu^2))));
    lower = max(cs*1e-5, min(0.2*cs, 0.1*thinEstimate));
    separation = 1e-8;

    roots = rootsInInterval(fd, cl, cs, family, lower, cs*(1-separation));
    if strcmp(family, 'S')
        roots = [roots, rootsInInterval(fd, cl, cs, family, ...
            cs*(1+separation), cl*(1-separation))]; %#ok<AGROW>
    end
    if isempty(roots)
        error('harbut:guidedWave:rootFailure', ...
            'Failed to locate the %s0 Rayleigh-Lamb root at fd=%g Hz m.', ...
            family, fd);
    end
    cp = min(roots);
end


function roots = rootsInInterval(fd, cl, cs, family, lower, upper)
    nScan = 360;
    roots = [];
    if lower >= upper
        return
    end
    grid = logspace(log10(lower), log10(upper), nScan);
    residual = zeros(size(grid));
    for index = 1:nScan
        residual(index) = lambResidual(grid(index), fd, cl, cs, family);
    end
    for index = 1:nScan-1
        leftValue = residual(index);
        rightValue = residual(index+1);
        if ~isfinite(leftValue) || ~isfinite(rightValue)
            continue
        end
        if leftValue == 0
            root = grid(index);
        elseif leftValue*rightValue < 0
            root = bisectRoot(grid(index), grid(index+1), fd, cl, cs, family);
        else
            continue
        end
        if isempty(roots) || abs(root-roots(end)) > 1e-8*root
            roots(end+1) = root; %#ok<AGROW>
        end
    end
end


function root = bisectRoot(left, right, fd, cl, cs, family)
    fLeft = lambResidual(left, fd, cl, cs, family);
    for iteration = 1:70
        middle = 0.5*(left+right);
        fMiddle = lambResidual(middle, fd, cl, cs, family);
        if fMiddle == 0
            root = middle;
            return
        end
        if fLeft*fMiddle <= 0
            right = middle;
        else
            left = middle;
            fLeft = fMiddle;
        end
    end
    root = 0.5*(left+right);
end


function value = lambResidual(cp, fd, cl, cs, family)
    z = pi*fd/cp;
    if cp < cs
        alpha = sqrt(max(0, 1-(cp/cl)^2));
        beta = sqrt(max(0, 1-(cp/cs)^2));
        factor = (1+beta^2)^2;
        if strcmp(family, 'S')
            value = factor*tanh(beta*z) - 4*alpha*beta*tanh(alpha*z);
        else
            value = factor*tanh(alpha*z) - 4*alpha*beta*tanh(beta*z);
        end
        return
    end

    alpha = sqrt(max(0, 1-(cp/cl)^2));
    beta = sqrt(max(0, (cp/cs)^2-1));
    factor = (beta^2-1)^2;
    angle = beta*z;
    if strcmp(family, 'S')
        value = factor*sin(angle) - 4*alpha*beta*cos(angle)*tanh(alpha*z);
    else
        value = 4*alpha*beta*sin(angle) + factor*cos(angle)*tanh(alpha*z);
    end
end
