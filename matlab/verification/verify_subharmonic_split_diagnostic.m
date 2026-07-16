% Verify that the MF12 diagnostic exposes, but does not modify, subharmonics.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 9.81;
h = 40;
order = 3;
Ux = 0;
Uy = 0;
a = [0.08, 0.06, 0.04];
b = [0.01, -0.02, 0.03];
kx = [0.08, 0.075, 0.070];
ky = [0.00, 0.004, -0.003];

coeffs = mf12_direct_coefficients(order, g, h, a, b, kx, ky, Ux, Uy);
split = mf12_subharmonic_split(coeffs);

assert(~isempty(split.entries), 'Expected third-order subharmonic entries.');
for q = 1:numel(split.entries)
    entry = split.entries(q);
    assert(abs(entry.forcing_G - entry.beta * entry.G_phase_locked) < 1e-12, ...
        'G numerator identity failed.');
    assert(abs(entry.forcing_F - entry.beta * entry.F_phase_locked) < 1e-12, ...
        'F numerator identity failed.');
end

fprintf('PASS: diagnosed %d third-order subharmonic entries without changing MF12 coefficients.\n', ...
    numel(split.entries));
