% Regression: MF12 third-order particular family plus explicit free targets.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 1;
h = 20;
a = [0.04, 0.03, 0.02];
b = [0, 0, 0];
kx = [1, 1.5, 3.5]; % Avoid K=0 mean/set-down targets.
ky = [0, 0, 0];
coeffs = mf12_direct_coefficients(3, g, h, a, b, kx, ky, 0, 0);
Lx = 4 * pi;
Nx = 256;

[eta0, phi0, x, family] = mf12_third_subharmonic_initial_family_1d( ...
    coeffs, Lx, Nx, []);
[etaDirect, phiDirect] = mf12_complete_third_subharmonic_surface(coeffs, x);
assert(max(abs(eta0(:) - etaDirect(:))) < 1e-12 && ...
    max(abs(phi0(:) - phiDirect(:))) < 1e-12, ...
    'mf12_initial_family:particularRecovery', ...
    'H=[] must reproduce the original MF12 third-subharmonic particular field.');

H = complex(zeros(numel(family.K), 1));
H(1) = 2e-4 - 3e-5i;
[etaH, phiH] = mf12_third_subharmonic_initial_family_1d(coeffs, Lx, Nx, H);
expectedEta = real(H(1) .* exp(1i .* family.K(1) .* x));
expectedPhi = real(1i .* family.mu_free(1) .* H(1) .* exp(1i .* family.K(1) .* x));
assert(max(abs((etaH(:) - eta0(:)) - expectedEta(:))) < 1e-12 && ...
    max(abs((phiH(:) - phi0(:)) - expectedPhi(:))) < 1e-12, ...
    'mf12_initial_family:freeWaveRecovery', ...
    'The explicit homogeneous target must satisfy its linear free-wave pair.');

fprintf('PASS: MF12 particular field plus explicit t=0 free-wave family.\n');
