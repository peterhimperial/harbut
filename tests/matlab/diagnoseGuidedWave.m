function stats = diagnoseGuidedWave()
%DIAGNOSEGUIDEDWAVE Check isotropic guided-wave utilities and mappings.

    repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    addpath(fullfile(repoRoot, 'matlab'));

    E = 200e9;
    nu = 0.3;
    rho = 7800;

    [cl, cs] = harbut.guidedWave.elasticWaveSpeeds('E', E, 'nu', nu, 'rho', rho);
    [ERecovered, nuRecovered] = harbut.guidedWave.elasticConstants(cl, cs, rho);
    stats.materialRelativeError = abs(ERecovered-E)/E;
    stats.poissonError = abs(nuRecovered-nu);
    assert(stats.materialRelativeError < 5e-15);
    assert(stats.poissonError < 5e-15);

    [cpModuli, cgModuli] = harbut.guidedWave.velocities(50e3, 10e-3, 'A0', ...
        'E', E, 'nu', nu, 'rho', rho);
    [cpSpeeds, cgSpeeds] = harbut.guidedWave.velocities(50e3, 10e-3, 'A0', ...
        'cl', cl, 'cs', cs, 'rho', rho);
    assert(max(abs([cpSpeeds-cpModuli, cgSpeeds-cgModuli])) < 1e-10);

    [cpA0, cgA0] = harbut.guidedWave.velocities(50e3, 10e-3, 'A0', ...
        'E', E, 'nu', nu, 'rho', rho);
    [cpS0, cgS0] = harbut.guidedWave.velocities(50e3, 10e-3, 'S0', ...
        'E', E, 'nu', nu, 'rho', rho);
    stats.a0 = [cpA0, cgA0];
    stats.s0 = [cpS0, cgS0];
    assert(abs(cpA0-1867.63461814669) < 2e-8);
    assert(abs(cgA0-2901.69409393) < 2e-5);
    assert(abs(cpS0-5293.45118841282) < 2e-8);
    assert(abs(cgS0-5263.06474929) < 2e-5);

    extensional = sqrt(E/(rho*(1-nu^2)));
    [cpS0Low, cgS0Low] = harbut.guidedWave.velocities(100, 10e-3, 'S0', ...
        'E', E, 'nu', nu, 'rho', rho);
    [cpA0Low, cgA0Low] = harbut.guidedWave.velocities(100, 10e-3, 'A0', ...
        'E', E, 'nu', nu, 'rho', rho);
    assert(abs(cpS0Low/extensional-1) < 1e-7);
    assert(abs(cgS0Low/extensional-1) < 1e-7);
    assert(abs(cgA0Low/(2*cpA0Low)-1) < 8e-4);

    [cpSH0, cgSH0] = harbut.guidedWave.velocities(50e3, 10e-3, 'SH0', ...
        'E', E, 'nu', nu, 'rho', rho);
    assert(cpSH0 == cs && cgSH0 == cs);
    [cpSH1, cgSH1] = harbut.guidedWave.velocities(200e3, 10e-3, 'SH1', ...
        'E', E, 'nu', nu, 'rho', rho);
    cutoff = cs/(2*10e-3);
    factor = sqrt(1-(cutoff/200e3)^2);
    assert(abs(cpSH1-cs/factor) < 1e-10);
    assert(abs(cgSH1-cs*factor) < 1e-10);
    [cpBelow, cgBelow] = harbut.guidedWave.velocities(100e3, 10e-3, 'SH1', ...
        'E', E, 'nu', nu, 'rho', rho);
    assert(isnan(cpBelow) && isnan(cgBelow));

    trueThickness = (8:12)*1e-3;
    [phaseVelocity, groupVelocity] = harbut.guidedWave.velocities( ...
        50e3, trueThickness, 'A0', 'E', E, 'nu', nu, 'rho', rho);
    recoveredFromGroup = harbut.guidedWave.thicknessFromGroupVelocity( ...
        groupVelocity, 50e3, 'A0', [7e-3 13e-3], ...
        'E', E, 'nu', nu, 'rho', rho, 'nSamples', 121);
    recoveredFromPhase = harbut.guidedWave.thicknessFromPhaseVelocity( ...
        phaseVelocity, 50e3, 'A0', [7e-3 13e-3], ...
        'E', E, 'nu', nu, 'rho', rho, 'nSamples', 121);
    stats.groupThicknessError = max(abs(recoveredFromGroup-trueThickness));
    stats.phaseThicknessError = max(abs(recoveredFromPhase-trueThickness));
    assert(stats.groupThicknessError < 2e-8);
    assert(stats.phaseThicknessError < 2e-8);

    bounds = [7e-3 13e-3];
    [phaseEndpoints, groupEndpoints] = harbut.guidedWave.velocities( ...
        50e3, bounds, 'A0', 'E', E, 'nu', nu, 'rho', rho);
    checkInverseRangeBehaviour(@harbut.guidedWave.thicknessFromGroupVelocity, ...
        groupEndpoints, 50e3, bounds, E, nu, rho);
    checkInverseRangeBehaviour(@harbut.guidedWave.thicknessFromPhaseVelocity, ...
        phaseEndpoints, 50e3, bounds, E, nu, rho);

    caught = false;
    try
        harbut.guidedWave.thicknessFromGroupVelocity(3000, 100e3, 'A0', ...
            [5e-3 30e-3], 'E', E, 'nu', nu, 'rho', rho, 'nSamples', 101);
    catch err
        caught = strcmp(err.identifier, 'harbut:guidedWave:nonMonotonic');
    end
    assert(caught, 'Expected non-monotonic group-velocity inversion to be rejected.');

    caught = false;
    try
        harbut.guidedWave.thicknessFromPhaseVelocity(cs, 50e3, 'SH0', ...
            [5e-3 30e-3], 'E', E, 'nu', nu, 'rho', rho, 'nSamples', 101);
    catch err
        caught = strcmp(err.identifier, 'harbut:guidedWave:constantPhaseVelocity');
    end
    assert(caught, 'Expected constant phase-velocity branch to be rejected.');

    fprintf('Guided-wave material round-trip error = %.3g\n', stats.materialRelativeError);
    fprintf('A0 @ 50 kHz, 10 mm: cp = %.6f, cg = %.6f m/s\n', cpA0, cgA0);
    fprintf('S0 @ 50 kHz, 10 mm: cp = %.6f, cg = %.6f m/s\n', cpS0, cgS0);
    fprintf('Group-velocity thickness mapping max error = %.3g m\n', stats.groupThicknessError);
    fprintf('Phase-velocity thickness mapping max error = %.3g m\n', stats.phaseThicknessError);
    fprintf('Guided-wave checks passed.\n');
end


function checkInverseRangeBehaviour(inverseFunction, endpoints, frequency, bounds, E, nu, rho)
    lowVelocity = min(endpoints)-100;
    highVelocity = max(endpoints)+100;
    target = [mean(endpoints) NaN; lowVelocity highVelocity];

    mapped = inverseFunction(target, frequency, 'A0', bounds, ...
        'E', E, 'nu', nu, 'rho', rho, 'nSamples', 121);
    assert(isequal(size(mapped), size(target)));
    assert(isnan(mapped(1,2)));
    assert(isnan(mapped(2,1)) && isnan(mapped(2,2)));

    clipped = inverseFunction(target, frequency, 'A0', bounds, ...
        'E', E, 'nu', nu, 'rho', rho, 'nSamples', 121, 'clip', true);
    assert(isequal(size(clipped), size(target)));
    assert(isnan(clipped(1,2)));
    assert(max(abs(sort(clipped(2,:))-bounds)) < 1e-15);
end
