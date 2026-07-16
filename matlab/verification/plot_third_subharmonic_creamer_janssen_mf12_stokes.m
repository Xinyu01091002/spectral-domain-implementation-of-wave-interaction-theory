% Third-order difference/odd-fundamental comparison on the established
% 22-mode deep-water unidirectional group at t=0.  Janssen combines its
% non-diagonal R catalogue and the continuous-limit diagonal action map;
% mapped MF12 and Creamer are complete odd-fundamental fields.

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

% Four phase shifts isolate the complete phase-one odd field of the mapped
% MF12 reconstruction.  Subtracting the linear field leaves the strict
% third-order difference/odd-fundamental contribution.
phaseList = (0:3) * pi / 2;
etaPhase = zeros(4, Nx);
phiPhase = zeros(4, Nx);
for phaseIndex = 1:4
    phase = phaseList(phaseIndex);
    coeffsPhase = mf12_direct_coefficients(3, g, h, ...
        a * cos(phase), a * sin(phase), kx, ky, 0, 0);
    coeffsPhase = mf12_set_target_free_modes(coeffsPhase, []);
    [etaPhase(phaseIndex, :), phiPhase(phaseIndex, :), X] = ...
        mf12_canonical_t0_surface_deepwater_1d( ...
        coeffsPhase, Lx, Ly, Nx, Ny);
end
extracted = extract_four_phase_components_1d(etaPhase, phiPhase);
x = X(1, :);
etaLinear = sum(a(:) .* cos(kx(:) * x), 1);
phiLinear = linear_surface_potential(etaLinear, x, g);
etaMF12 = extracted.eta1_total - etaLinear;
phiMF12 = extracted.phi1_total - phiLinear;

% Janssen: non-diagonal regular catalogue plus its separately derived
% diagonal action map.  The potential action term comes from B2-B3, not the
% linear eta-to-phi map.
coeffsZero = mf12_direct_coefficients(3, g, h, a, zeros(size(a)), ...
    kx, ky, 0, 0);
[etaR, phiR] = janssen_deepwater_regular_subharmonic_spectral_1d( ...
    coeffsZero, Lx, Nx, 0);
[etaD, phiD] = janssen_deepwater_diagonal_action_spectral_1d( ...
    coeffsZero, Lx, Nx);
etaJanssen = reshape(etaR, 1, []) + reshape(etaD, 1, []);
phiJanssen = reshape(phiR, 1, []) + reshape(phiD, 1, []);

% Creamer is the previously verified closed 256-mode lambda-flow result;
% it is already Richardson-extracted to strict cubic order for this exact
% primary spectrum.  Reuse it rather than re-running the expensive flow.
creamerData = readtable(fullfile(scriptDir, ...
    'creamer_janssen_new_mf12_same_spectrum.csv'));
xCreamer = creamerData.x_m.';
etaCreamer = creamerData.eta_creamer_cubic_m.';
phiCreamer = creamerData.phi_creamer_cubic_m2ps.';

x(x >= Lx / 2) = x(x >= Lx / 2) - Lx;
[x, order] = sort(x);
etaJanssen = etaJanssen(order);
phiJanssen = phiJanssen(order);
etaMF12 = etaMF12(order);
phiMF12 = phiMF12(order);
assert(max(abs(x - xCreamer)) < 1e-12, 'Creamer grid differs.');

omegaP = sqrt(g * kp);
Aenv = sum(a(:) .* exp(1i .* (kx(:) - kp) * x), 1);
etaStokes31 = real((-1 / 8) * kp^2 .* abs(Aenv).^2 .* Aenv .* ...
    exp(1i * kp * x));
phiStokes31 = imag((-3 / 8) * kp * omegaP .* abs(Aenv).^2 .* Aenv .* ...
    exp(1i * kp * x));

focus = abs(x) <= 800;
etaCreamerStats = comparison_stats(etaCreamer, etaMF12, focus);
phiCreamerStats = comparison_stats(phiCreamer, phiMF12, focus);
etaStokesStats = comparison_stats(etaStokes31, etaMF12, focus);
phiStokesStats = comparison_stats(phiStokes31, phiMF12, focus);

blue = [0.04, 0.38, 0.68];
green = [0.16, 0.57, 0.34];
magenta = [0.79, 0.18, 0.46];
orange = [0.82, 0.42, 0.08];
fig = figure('Color', 'w', 'Position', [80, 100, 1320, 620]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot(x(focus), etaCreamer(focus), 'Color', green, 'LineWidth', 1.20); hold on;
plot(x(focus), etaJanssen(focus), 'Color', blue, 'LineWidth', 1.55);
plot(x(focus), etaMF12(focus), '--', 'Color', magenta, 'LineWidth', 1.10);
plot(x(focus), etaStokes31(focus), 'Color', orange, 'LineWidth', 1.10);
grid on; xlim([-800, 800]); xlabel('x (m)'); ylabel('\eta_3 (m)');
title(sprintf('Elevation; Creamer/MF12 corr = %.6f', ...
    etaCreamerStats.correlation));
legend({'Creamer strict cubic odd field', 'Janssen diagonal action + R', ...
    'mapped MF12 canonical t=0', 'narrow-band Stokes \eta_{31}'}, ...
    'Location', 'northwest');

nexttile;
plot(x(focus), phiCreamer(focus), 'Color', green, 'LineWidth', 1.20); hold on;
plot(x(focus), phiJanssen(focus), 'Color', blue, 'LineWidth', 1.55);
plot(x(focus), phiMF12(focus), '--', 'Color', magenta, 'LineWidth', 1.10);
plot(x(focus), phiStokes31(focus), 'Color', orange, 'LineWidth', 1.10);
grid on; xlim([-800, 800]); xlabel('x (m)'); ylabel('\phi_{S,3} (m^2/s)');
title(sprintf('Surface potential; Creamer/MF12 corr = %.6f', ...
    phiCreamerStats.correlation));
legend({'Creamer strict cubic odd field', 'Janssen diagonal action + R', ...
    'mapped MF12 canonical t=0', 'narrow-band Stokes \psi_{31}'}, ...
    'Location', 'northwest');

sgtitle(sprintf(['Third-order difference/odd-fundamental at t=0: ', ...
    'same 22-mode deep-water group, k_p=%.4f m^{-1}, A k_p=%.3f'], ...
    kp, Akp));

pngPath = fullfile(scriptDir, ...
    'third_subharmonic_creamer_janssen_mf12_stokes.png');
exportgraphics(fig, pngPath, 'Resolution', 180);

waveforms = table(x(:), etaCreamer(:), etaJanssen(:), etaMF12(:), ...
    etaStokes31(:), phiCreamer(:), phiJanssen(:), phiMF12(:), ...
    phiStokes31(:), 'VariableNames', {'x_m', 'eta_creamer_m', ...
    'eta_janssen_completed_m', 'eta_mf12_mapped_m', 'eta_stokes31_m', ...
    'phi_creamer_m2ps', 'phi_janssen_completed_m2ps', ...
    'phi_mf12_mapped_m2ps', 'phi_stokes31_m2ps'});
csvPath = fullfile(scriptDir, ...
    'third_subharmonic_creamer_janssen_mf12_stokes.csv');
writetable(waveforms, csvPath);

fprintf('Third-subharmonic Creamer/Janssen/MF12/Stokes comparison\n');
fprintf('  completed Janssen/MF12 separation {eta,phi} = {%.3e, %.3e}\n', ...
    max(abs(etaJanssen - etaMF12)), max(abs(phiJanssen - phiMF12)));
fprintf('  Creamer/MF12 corr {eta,phi} = {%.8f, %.8f}\n', ...
    etaCreamerStats.correlation, phiCreamerStats.correlation);
fprintf('  Creamer/MF12 scale {eta,phi} = {%.8f, %.8f}\n', ...
    etaCreamerStats.scale, phiCreamerStats.scale);
fprintf('  Stokes31/MF12 corr {eta,phi} = {%.8f, %.8f}\n', ...
    etaStokesStats.correlation, phiStokesStats.correlation);
fprintf('  PNG: %s\n  CSV: %s\n', pngPath, csvPath);

function phi = linear_surface_potential(eta, x, g)
N = numel(eta);
dx = mean(diff(x));
L = N * dx;
mode = [0:(N / 2), (-N / 2 + 1):-1];
k = (2 * pi / L) * mode;
etaHat = fft(eta) / N;
phiHat = zeros(size(etaHat));
phiHat(k > 0) = -1i * sqrt(g ./ k(k > 0)) .* etaHat(k > 0);
phiHat(k < 0) = 1i * sqrt(g ./ abs(k(k < 0))) .* etaHat(k < 0);
phi = real(ifft(phiHat * N));
end

function out = comparison_stats(candidate, reference, mask)
candidate = candidate(mask);
reference = reference(mask);
correlationMatrix = corrcoef(candidate, reference);
out.correlation = correlationMatrix(1, 2);
out.scale = dot(candidate, reference) / dot(reference, reference);
end
