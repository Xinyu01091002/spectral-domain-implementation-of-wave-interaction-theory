% Regression: opt-in direct reconstruction of every MF12 third-order sign branch.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 9.81;
h = 0.3;
a = [2.0e-3, -1.5e-3, 1.2e-3, 0.8e-3];
b = [0.3e-3, 0.4e-3, -0.2e-3, 0.1e-3];
kx = [2, 5, 9, 15];
ky = zeros(size(kx));
Lx = 2*pi;
Ly = 2*pi;
Nx = 128;
Ny = 1;
t = 0;

coeffs = mf12_direct_coefficients(3, g, h, a, b, kx, ky, 0, 0);
coeffs.third_order_subharmonic_mode = 'include';

[etaSpectral, phiSpectral, X, Y] = mf12_spectral_surface( ...
    coeffs, Lx, Ly, Nx, Ny, t);
[etaDirect, phiDirect] = mf12_direct_surface(3, coeffs, X, Y, t);

etaError = max(abs(etaDirect(:) - etaSpectral(:)));
phiError = max(abs(phiDirect(:) - phiSpectral(:)));
etaScale = max(1, max(abs(etaDirect(:))));
phiScale = max(1, max(abs(phiDirect(:))));

fprintf('complete signed surface eta relative error: %.3e\n', etaError / etaScale);
fprintf('complete signed surface phi relative error: %.3e\n', phiError / phiScale);
assert(etaError / etaScale < 2e-11 && phiError / phiScale < 2e-11, ...
    'mf12_complete_surface:directSpectralMismatch', ...
    'Opt-in direct and spectral complete signed reconstructions disagree.');

% Backwards compatibility: without the explicit include flag, the direct
% path must retain the historical superharmonic-only result.
coeffsDefault = rmfield(coeffs, 'third_order_subharmonic_mode');
[etaDefault, phiDefault] = mf12_direct_surface(3, coeffsDefault, X, Y, t);
coeffsSkip = coeffs;
coeffsSkip.third_order_subharmonic_mode = 'skip';
[etaSkip, phiSkip] = mf12_direct_surface(3, coeffsSkip, X, Y, t);

assert(max(abs(etaDefault(:) - etaSkip(:))) < 1e-13 && ...
    max(abs(phiDefault(:) - phiSkip(:))) < 1e-13, ...
    'mf12_complete_surface:defaultBehaviorChanged', ...
    'The default direct reconstruction no longer matches historical skip mode.');

signedIncrement = max(abs(etaDirect(:) - etaSkip(:))) ...
    + max(abs(phiDirect(:) - phiSkip(:)));
assert(signedIncrement > 1e-12, ...
    'mf12_complete_surface:noSignedIncrement', ...
    'The include mode did not add any third-order minus branch.');

fprintf('PASS: complete +/- reconstruction is opt-in and default behavior is unchanged.\n');
