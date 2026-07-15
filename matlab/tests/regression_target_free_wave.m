% Regression: independent retained target free waves use the spectral MF12 convention exactly.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 9.81;
h = 20;
Ux = 0.3;
Uy = -0.1;
Lx = 200;
Ly = 160;
Nx = 128;
Ny = 96;
t = 1.7;

% Zero primary amplitude isolates the retained target branch.
coeffs = mf12_direct_coefficients(1, g, h, 0, 0, 0.2, 0.1, Ux, Uy);
targetFree.kx = [2*pi*5/Lx, -2*pi*3/Lx];
targetFree.ky = [2*pi*2/Ly, 2*pi*4/Ly];
targetFree.hC = [0.017, -0.011];
targetFree.hS = [-0.009, 0.014];
coeffs = mf12_set_target_free_modes(coeffs, targetFree);

[eta, phiS, X, Y] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);

etaExpected = zeros(size(X));
phiExpected = Ux * X + Uy * Y;
for q = 1:numel(targetFree.kx)
    kk = hypot(targetFree.kx(q), targetFree.ky(q));
    omega1 = sqrt(g * kk * tanh(h * kk));
    omega = targetFree.kx(q) * Ux + targetFree.ky(q) * Uy + omega1;
    mu = -omega1 / kk * coth(h * kk);
    theta = omega * t - targetFree.kx(q) * X - targetFree.ky(q) * Y;
    etaExpected = etaExpected + targetFree.hC(q) * cos(theta) + targetFree.hS(q) * sin(theta);
    phiExpected = phiExpected + mu * (targetFree.hC(q) * sin(theta) - targetFree.hS(q) * cos(theta));
end

etaResidual = max(abs(eta(:) - etaExpected(:)));
phiResidual = max(abs(phiS(:) - phiExpected(:)));
fprintf('Target-free spectral residuals {eta,phi} = {%.16e, %.16e}\n', ...
    etaResidual, phiResidual);
assert(etaResidual < 1e-11 && phiResidual < 1e-11, ...
    'retained target-free spectral reconstruction failed.');
fprintf('PASS: target-free spectral residuals {eta,phi} = {%.3e, %.3e}\n', ...
    etaResidual, phiResidual);

% Optional pC/pS override must preserve eta while independently reconstructing phiS.
targetFree.pC = [0.083, -0.041];
targetFree.pS = [-0.026, 0.052];
coeffs = mf12_set_target_free_modes(coeffs, targetFree);
[etaOverride, phiOverride] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);
phiOverrideExpected = Ux * X + Uy * Y;
for q = 1:numel(targetFree.kx)
    kk = hypot(targetFree.kx(q), targetFree.ky(q));
    omega1 = sqrt(g * kk * tanh(h * kk));
    omega = targetFree.kx(q) * Ux + targetFree.ky(q) * Uy + omega1;
    theta = omega * t - targetFree.kx(q) * X - targetFree.ky(q) * Y;
    phiOverrideExpected = phiOverrideExpected + targetFree.pC(q) * sin(theta) ...
        - targetFree.pS(q) * cos(theta);
end
etaOverrideResidual = max(abs(etaOverride(:) - etaExpected(:)));
phiOverrideResidual = max(abs(phiOverride(:) - phiOverrideExpected(:)));
fprintf('Target-free independent-pair residuals {eta,phi} = {%.16e, %.16e}\n', ...
    etaOverrideResidual, phiOverrideResidual);
assert(etaOverrideResidual < 1e-11 && phiOverrideResidual < 1e-11, ...
    'retained target-free independent surface-pair reconstruction failed.');
fprintf('PASS: target-free independent-pair residuals {eta,phi} = {%.3e, %.3e}\n', ...
    etaOverrideResidual, phiOverrideResidual);
