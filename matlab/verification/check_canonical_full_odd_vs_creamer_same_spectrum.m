% Diagnostic: recover the complete phase-fundamental cubic field from the
% canonical-t0 MF12 surface before comparing it with Creamer's four-phase
% odd-fundamental result. This retains the diagonal carrier cubic terms
% that are absent from the standalone Janssen non-diagonal R catalogue.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

creamerRoot = 'C:\Research\Some Creamer\MATLAB';
addpath(fullfile(creamerRoot, 'core'));
addpath(fullfile(creamerRoot, 'unidirectional'));

g = 9.81;
kp = 0.0279;
h = 100 / kp;
kwLeft = 0.004606;
alphaEnvelope = 8;
kwRight = sqrt(kp^2 / (2 * log(10^alphaEnvelope)));
Akp = 0.12;
Afocus = Akp / kp;
Lx = 4000;
Ly = 100;
Nx = 2048;
Ny = 1;
dk = 2 * pi / Lx;

kIndex = ceil((kp - 4 * kwLeft) / dk):floor((kp + 4 * kwRight) / dk);
kx = kIndex * dk;
ky = zeros(size(kx));
width = kwRight * ones(size(kx));
width(kx < kp) = kwLeft;
shape = exp(-(kx - kp).^2 ./ (2 * width.^2));
keep = shape >= 1e-3;
kx = kx(keep);
ky = ky(keep);
shape = shape(keep);
a = Afocus * shape * dk / sum(shape * dk);
assert(numel(a) == 22, 'Expected the established 22-mode spectrum.');

phaseList = (0:3) * pi / 2;
etaPhase = zeros(4, Nx);
phiPhase = zeros(4, Nx);
xGrid = (0:Nx-1) .* (Lx / Nx);
etaLinearGrid = sum(a(:) .* cos(kx(:) * xGrid), 1);
for phaseIndex = 1:4
    phase = phaseList(phaseIndex);
    % The MF12 (a,b) convention must reproduce the exact global Fourier
    % phase shift used by Creamer's four-phase helper before any nonlinear
    % comparison is meaningful.
    linearCoeffs = mf12_direct_coefficients(1, g, h, ...
        a * cos(phase), a * sin(phase), kx, ky, 0, 0);
    [etaLinearMF12, ~, XLinear] = mf12_spectral_surface( ...
        linearCoeffs, Lx, Ly, Nx, Ny, 0);
    etaLinearCreamerPhase = apply_global_phase_shift_1d( ...
        etaLinearGrid, xGrid, phase);
    assert(max(abs(etaLinearMF12(1, :) - etaLinearCreamerPhase)) < 1e-12 && ...
        max(abs(XLinear(1, :) - xGrid)) < 1e-12, ...
        'MF12 (a,b) phase convention does not match Creamer phase shift.');
    coeffs = mf12_direct_coefficients(3, g, h, ...
        a * cos(phase), a * sin(phase), kx, ky, 0, 0);
    coeffs = mf12_set_target_free_modes(coeffs, []);
    [eta, phiS, X] = mf12_canonical_t0_surface_deepwater_1d( ...
        coeffs, Lx, Ly, Nx, Ny);
    etaPhase(phaseIndex, :) = eta(1, :);
    phiPhase(phaseIndex, :) = phiS(1, :);
end

extracted = extract_four_phase_components_1d(etaPhase, phiPhase);
x = X(1, :);
etaLinear = etaLinearGrid;
phiLinear = linear_surface_potential(etaLinear, x, g);
etaCanonicalOddCubic = extracted.eta1_total - etaLinear;
phiCanonicalOddCubic = extracted.phi1_total - phiLinear;

% Existing strict-Creamer output, already computed with the same spectrum,
% a 256-mode closed plan, and low-amplitude Richardson extraction.
creamerData = readtable(fullfile(scriptDir, ...
    'creamer_janssen_new_mf12_same_spectrum.csv'));
xCreamer = creamerData.x_m.';
etaCreamer = creamerData.eta_creamer_cubic_m.';
phiCreamer = creamerData.phi_creamer_cubic_m2ps.';
x(x >= Lx / 2) = x(x >= Lx / 2) - Lx;
[x, order] = sort(x);
etaCanonicalOddCubic = etaCanonicalOddCubic(order);
phiCanonicalOddCubic = phiCanonicalOddCubic(order);
assert(max(abs(x - xCreamer)) < 1e-12, 'Grid mismatch.');

focus = abs(x) <= 800;
etaStats = compare_fields(etaCreamer, etaCanonicalOddCubic, focus);
phiStats = compare_fields(phiCreamer, phiCanonicalOddCubic, focus);

fprintf('Canonical full odd-fundamental versus Creamer\n');
fprintf('  max |eta| {Creamer,canonical-full-odd} = {%.12g, %.12g}\n', ...
    max(abs(etaCreamer)), max(abs(etaCanonicalOddCubic)));
fprintf('  max |phi| {Creamer,canonical-full-odd} = {%.12g, %.12g}\n', ...
    max(abs(phiCreamer)), max(abs(phiCanonicalOddCubic)));
fprintf('  corr {eta,phi} = {%.12g, %.12g}\n', ...
    etaStats.correlation, phiStats.correlation);
fprintf('  scale {eta,phi} = {%.12g, %.12g}\n', ...
    etaStats.scale, phiStats.scale);

function phi = linear_surface_potential(eta, x, g)
N = numel(eta);
dx = mean(diff(x));
L = N * dx;
mode = [0:(N / 2), (-N / 2 + 1):-1];
k = (2 * pi / L) * mode;
etaHat = fft(eta) / N;
phiHat = zeros(size(etaHat));
positive = k > 0;
negative = k < 0;
phiHat(positive) = -1i * sqrt(g ./ k(positive)) .* etaHat(positive);
phiHat(negative) = 1i * sqrt(g ./ abs(k(negative))) .* etaHat(negative);
phi = real(ifft(phiHat * N));
end

function out = compare_fields(candidate, reference, mask)
candidate = candidate(mask);
reference = reference(mask);
correlationMatrix = corrcoef(candidate, reference);
out.correlation = correlationMatrix(1, 2);
out.scale = dot(candidate, reference) / dot(reference, reference);
end
