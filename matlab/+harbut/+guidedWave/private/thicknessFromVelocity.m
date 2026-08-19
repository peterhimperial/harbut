function thickness = thicknessFromVelocity(targetVelocity, frequency, mode, thicknessBounds, velocityKind, varargin)
%THICKNESSFROMVELOCITY Shared bounded inverse for phase/group velocity.

    if ~(strcmp(velocityKind, 'phase') || strcmp(velocityKind, 'group'))
        error('harbut:guidedWave:velocityKind', ...
            'velocityKind must be ''phase'' or ''group''.')
    end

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
    if any(isinf(targetVelocity(:)))
        error(['harbut:guidedWave:' velocityKind 'Velocity'], ...
            '%sVelocity must not contain infinities.', velocityKind);
    end

    materialArgs = materialArguments(values);
    thicknessCurve = linspace(thicknessBounds(1), thicknessBounds(2), values.nSamples);
    [phaseCurve, groupCurve] = harbut.guidedWave.velocities( ...
        frequency, thicknessCurve, mode, materialArgs{:});
    if strcmp(velocityKind, 'phase')
        velocityCurve = phaseCurve;
        velocityLabel = 'Phase velocity';
        constantIdentifier = 'harbut:guidedWave:constantPhaseVelocity';
    else
        velocityCurve = groupCurve;
        velocityLabel = 'Group velocity';
        constantIdentifier = 'harbut:guidedWave:constantGroupVelocity';
    end

    valid = isfinite(velocityCurve);
    if nnz(valid) < 2
        error('harbut:guidedWave:noPropagatingBranch', ...
            'The selected mode does not propagate across enough of thicknessBounds.');
    end
    thicknessCurve = thicknessCurve(valid);
    velocityCurve = velocityCurve(valid);

    differences = diff(velocityCurve);
    tolerance = 1e-9*max(1, max(abs(velocityCurve)));
    increasing = all(differences >= -tolerance);
    decreasing = all(differences <= tolerance);
    if ~(increasing || decreasing)
        error('harbut:guidedWave:nonMonotonic', ...
            ['%s is not monotonic across thicknessBounds; ', ...
             'narrow the bounds to select one branch.'], velocityLabel);
    end
    if max(velocityCurve)-min(velocityCurve) <= tolerance
        error(constantIdentifier, ...
            '%s is effectively constant across thicknessBounds.', velocityLabel);
    end
    if decreasing
        velocityCurve = fliplr(velocityCurve);
        thicknessCurve = fliplr(thicknessCurve);
    end

    query = double(targetVelocity);
    if values.clip
        query = min(max(query, velocityCurve(1)), velocityCurve(end));
        thickness = interp1(velocityCurve, thicknessCurve, query, 'linear');
    else
        thickness = interp1(velocityCurve, thicknessCurve, query, 'linear', NaN);
    end
    thickness(isnan(targetVelocity)) = NaN;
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
