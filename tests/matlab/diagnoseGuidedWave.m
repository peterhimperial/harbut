function stats = diagnoseGuidedWave()
%DIAGNOSEGUIDEDWAVE Check isotropic guided-wave utilities and mappings.

    repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    addpath(fullfile(repoRoot, 'matlab'));

    E = 200e9;
    nu = 0.3;
    rho = 7800;

    [cl, cs] = guidedWave.elasticWaveSpeeds('E', E, 'nu', nu, 'rho', rho);
    [ERecovered, nuRecovered] = guidedWave.elasticConstants(cl, cs, rho);
    stats.materialRelativeError = abs(ERecovered-E)/E;
    stats.poissonError = abs(nuRecovered-nu);
    assert(stats.materialRelativeError < 5e-15);
    assert(stats.poissonError < 5e-15);

    [cpModuli, cgModuli] = guidedWave.velocities(50e3, 10e-3, 'A0', ...
        'E', E, 'nu', nu, 'rho', rho);
    [cpSpeeds, cgSpeeds] = guidedWave.velocities(50e3, 10e-3, 'A0', ...
        'cl', cl, 'cs', cs, 'rho', rho);
    assert(max(abs([cpSpeeds-cpModuli, cgSpeeds-cgModuli])) < 1e-10);

    [cpA0, cgA0] = guidedWave.velocities(50e3, 10e-3, 'A0', ...
        'E', E, 'nu', nu, 'rho', rho);
    [cpS0, cgS0] = guidedWave.velocities(50e3, 10e-3, 'S0', ...
        'E', E, 'nu', nu, 'rho', rho);
    stats.a0 = [cpA0, cgA0];
    stats.s0 = [cpS0, cgS0];
    assert(abs(cpA0-1867.63461814669) < 2e-8);
    assert(abs(cgA0-2901.69409393) < 2e-5);
    assert(abs(cpS0-5293.45118841282) < 2e-8);
    assert(abs(cgS0-5263.06474929) < 2e-5);

    extensional = sqrt(E/(rho*(1-nu^2)));
    [cpS0Low, cgS0Low] = guidedWave.velocities(100, 10e-3, 'S0', ...
        'E', E, 'nu', nu, 'rho', rho);
    [cpA0Low, cgA0Low] = guidedWave.velocities(100, 10e-3, 'A0', ...
        'E', E, 'nu', nu, 'rho', rho);
    assert(abs(cpS0Low/extensional-1) < 1e-7);
    assert(abs(cgS0Low/extensional-1) < 1e-7);
    assert(abs(cgA0Low/(2*cpA0Low)-1) < 8e-4);

    [cpSH0, cgSH0] = guidedWave.velocities(50e3, 10e-3, 'SH0', ...
        'E', E, 'nu', nu, 'rho', rho);
    assert(cpSH0 == cs && cgSH0 == cs);
    [cpSH1, cgSH1] = guidedWave.velocities(200e3, 10e-3, 'SH1', ...
        'E', E, 'nu', nu, 'rho', rho);
    cutoff = cs/(2*10e-3);
    factor = sqrt(1-(cutoff/200e3)^2);
    assert(abs(cpSH1-cs/factor) < 1e-10);
    assert(abs(cgSH1-cs*factor) < 1e-10);
    [cpBelow, cgBelow] = guidedWave.velocities(100e3, 10e-3, 'SH1', ...
        'E', E, 'nu', nu, 'rho', rho);
    assert(isnan(cpBelow) && isnan(cgBelow));

    trueThickness = (8:12)*1e-3;
    [~, groupVelocity] = guidedWave.velocities(50e3, trueThickness, 'A0', ...
        'E', E, 'nu', nu, 'rho', rho);
    recoveredThickness = guidedWave.thicknessFromGroupVelocity( ...
        groupVelocity, 50e3, 'A0', [7e-3 13e-3], ...
        'E', E, 'nu', nu, 'rho', rho, 'nSamples', 121);
    stats.thicknessError = max(abs(recoveredThickness-trueThickness));
    assert(stats.thicknessError < 2e-8);

    caught = false;
    try
        guidedWave.thicknessFromGroupVelocity(3000, 100e3, 'A0', ...
            [5e-3 30e-3], 'E', E, 'nu', nu, 'rho', rho, 'nSamples', 101);
    catch err
        caught = strcmp(err.identifier, 'harbut:guidedWave:nonMonotonic');
    end
    assert(caught, 'Expected non-monotonic thickness inversion to be rejected.');

    fprintf('Guided-wave material round-trip error = %.3g\n', stats.materialRelativeError);
    fprintf('A0 @ 50 kHz, 10 mm: cp = %.6f, cg = %.6f m/s\n', cpA0, cgA0);
    fprintf('S0 @ 50 kHz, 10 mm: cp = %.6f, cg = %.6f m/s\n', cpS0, cgS0);
    fprintf('Thickness mapping max error = %.3g m\n', stats.thicknessError);
    fprintf('Guided-wave checks passed.\n');
end
