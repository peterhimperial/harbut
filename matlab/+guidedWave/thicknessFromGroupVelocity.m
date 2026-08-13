function thickness = thicknessFromGroupVelocity(groupVelocity, frequency, mode, thicknessBounds, varargin)
%THICKNESSFROMGROUPVELOCITY Invert group velocity on a bounded mode branch.
%
% thickness = guidedWave.thicknessFromGroupVelocity(groupVelocity, ...
%     frequency, mode, [minThickness maxThickness], ...
%     'E', E, 'nu', nu, 'rho', rho)
%
% Optional name-value arguments:
%   'nSamples'  Number of points in the inversion lookup (default 201).
%   'clip'      Clip out-of-range velocities to the supplied thickness bounds
%               instead of returning NaN (default false).
%
% The group-velocity curve must be monotonic over thicknessBounds. Narrow the
% bounds if necessary to choose a single physical branch explicitly.

    p = inputParser;
    addParameter(p, 'E', []);
    addParameter(p, 'nu', []);
    addParameter(p, 'rho', []);
    addParameter(p, 'cl', []);
    addParameter(p, 'cs', []);
    addParameter(p, 'nSamples', 201);
    addParameter(p, 'clip', false);
    parse(p, varargin{:});
    values = p.Results;

    validateattributes(frequency, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'positive'});
    validateattributes(thicknessBounds, {'numeric'}, ...
        {'vector', 'numel', 2, 'real', 'finite', 'positive'});
    thicknessBounds = double(thicknessBounds(:));
    if thicknessBounds(1) >= thicknessBounds(2)
        error('harbut:guidedWave:thicknessBounds', ...
            'thicknessBounds must be [minimum maximum].');
    end
    validateattributes(values.nSamples, {'numeric'}, ...
        {'scalar', 'integer', '>=', 20});
    if any(isinf(groupVelocity(:)))
        error('harbut:guidedWave:groupVelocity', ...
            'groupVelocity must not contain infinities.');
    end

    materialArgs = materialArguments(values);
    thicknessCurve = linspace(thicknessBounds(1), thicknessBounds(2), values.nSamples);
    [~, groupCurve] = guidedWave.velocities(frequency, thicknessCurve, mode, materialArgs{:});
    valid = isfinite(groupCurve);
    if nnz(valid) < 2
        error('harbut:guidedWave:noPropagatingBranch', ...
            'The selected mode does not propagate across enough of thicknessBounds.');
    end
    thicknessCurve = thicknessCurve(valid);
    groupCurve = groupCurve(valid);

    differences = diff(groupCurve);
    tolerance = 1e-9*max(1, max(abs(groupCurve)));
    increasing = all(differences >= -tolerance);
    decreasing = all(differences <= tolerance);
    if ~(increasing || decreasing)
        error('harbut:guidedWave:nonMonotonic', ...
            ['Group velocity is not monotonic across thicknessBounds; ', ...
             'narrow the bounds to select one branch.']);
    end
    if max(groupCurve)-min(groupCurve) <= tolerance
        error('harbut:guidedWave:constantGroupVelocity', ...
            'Group velocity is effectively constant across thicknessBounds.');
    end
    if decreasing
        groupCurve = fliplr(groupCurve);
        thicknessCurve = fliplr(thicknessCurve);
    end

    query = double(groupVelocity);
    if values.clip
        query = min(max(query, groupCurve(1)), groupCurve(end));
        thickness = interp1(groupCurve, thicknessCurve, query, 'linear');
    else
        thickness = interp1(groupCurve, thicknessCurve, query, 'linear', NaN);
    end
    thickness(isnan(groupVelocity)) = NaN;
end


function args = materialArguments(values)
    names = {'E', 'nu', 'rho', 'cl', 'cs'};
    args = {};
    for index = 1:numel(names)
        name = names{index};
        if ~isempty(values.(name))
            args(end+1:end+2) = {name, values.(name)}; %#ok<AGROW>
        end
    end
end
