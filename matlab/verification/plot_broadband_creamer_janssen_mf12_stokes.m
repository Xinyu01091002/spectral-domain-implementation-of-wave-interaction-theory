% Controlled broad-band, deep-water, unidirectional comparison at t=0.
% The band is deliberately chosen so 2*k_min-k_max>0.  Consequently every
% third-order phase-one target remains at positive k and Creamer's standard
% four-phase/Hilbert extraction has no negative-target ambiguity.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));
creamerRoot = 'C:\Research\Some Creamer\MATLAB';
addpath(fullfile(creamerRoot, 'core'));
addpath(fullfile(creamerRoot, 'unidirectional'));

g = 9.81;
kp = 0.0279;
h = 100 / kp;
Akp = 0.12;
Lx = 4000;
Ly = 100;
Nx = 1024;
Ny = 1;
dk = 2 * pi / Lx;
x = (0:Nx-1) * Lx / Nx;

% Twelve modes over k/kp=[0.676,1.239], with sigma_k/kp=0.215.  This is
% intentionally far outside the narrow-band diagnostic while retaining
% positive third-difference targets for an unambiguous Creamer separation.
kIndex = 12:23;
kx = kIndex * dk;
ky = zeros(size(kx));
sigmaK = 0.0060;
shape = exp(-(kx - kp).^2 ./ (2 * sigmaK^2));
Afocus = Akp / kp;
a = Afocus * shape * dk / sum(shape * dk);
assert(2 * min(kx) - max(kx) > 0, ...
    'broadbandFigure:negativeCreamerTarget', ...
    'The selected band would invalidate the four-phase Creamer separation.');

% Creamer is run only on this 12-mode group.  Its active plan must include
% all 256 Fourier bins: the generated second harmonics then remain active
% and can feed back into the cubic odd-fundamental at later lambda steps.
% The cubic band ends at mode 69, well below the 256-point Nyquist limit.
NxCreamer = 256;
xCreamer = (0:NxCreamer-1) * Lx / NxCreamer;
xCreamer(xCreamer >= Lx / 2) = xCreamer(xCreamer >= Lx / 2) - Lx;
xCreamer = sort(xCreamer);
creamerCfg = struct('g', g, 'depth_h', h, ...
    'kernel_model', 'deep_water_1989', 'energy_fraction', 1 - 1e-11, ...
    'min_active_modes', NxCreamer, 'max_active_modes', NxCreamer, ...
    'n_lambda_steps', 10, 'n_picard_iters', 3, ...
    'lambda_flow_model', 'canonical_pair', ...
    'propagation_direction_deg', 0, 'preserve_mean', true, 'verbose', false);
high = 1/4;
low = 1/8;
tCreamer = tic;
[etaCreamerHigh, phiCreamerHigh] = creamer_odd_field( ...
    high .* a, kx, xCreamer, creamerCfg, g);
[etaCreamerLow, phiCreamerLow] = creamer_odd_field( ...
    low .* a, kx, xCreamer, creamerCfg, g);
creamerRuntime = toc(tCreamer);
etaCreamerCoarse = (32 .* etaCreamerLow - etaCreamerHigh) ./ (3 .* high^3);
phiCreamerCoarse = (32 .* phiCreamerLow - phiCreamerHigh) ./ (3 .* high^3);
etaCreamer = periodic_fourier_resample(etaCreamerCoarse, Nx);
phiCreamer = periodic_fourier_resample(phiCreamerCoarse, Nx);

% Janssen: continuous diagonal action plus the finite non-diagonal R map.
coeffs = mf12_direct_coefficients(3, g, h, a, zeros(size(a)), kx, ky, 0, 0);
[etaR, phiR] = janssen_deepwater_regular_subharmonic_spectral_1d( ...
    coeffs, Lx, Nx, 0);
[etaD, phiD] = janssen_deepwater_diagonal_action_spectral_1d( ...
    coeffs, Lx, Nx);
etaJanssen = reshape(etaR, 1, []) + reshape(etaD, 1, []);
phiJanssen = reshape(phiR, 1, []) + reshape(phiD, 1, []);

% Completed MF12 uses the mapped primary labels, R, and the deterministic
% diagonal-potential completion.  Eight global phases avoid the 4-phase
% h=3/-1 alias in this independent MF12 extraction.
[etaMF12High, phiMF12High] = mf12_odd_field( ...
    high .* a, kx, g, h, Lx, Ly, Nx, Ny);
[etaMF12Low, phiMF12Low] = mf12_odd_field( ...
    low .* a, kx, g, h, Lx, Ly, Nx, Ny);
etaMF12 = (32 .* etaMF12Low - etaMF12High) ./ (3 .* high^3);
phiMF12 = (32 .* phiMF12Low - phiMF12High) ./ (3 .* high^3);

% Narrow-band Stokes reference: it keeps only the envelope-local carrier
% coefficient and is expected to deteriorate at this prescribed bandwidth.
xPlot = x;
xPlot(xPlot >= Lx / 2) = xPlot(xPlot >= Lx / 2) - Lx;
[xPlot, order] = sort(xPlot);
% The Creamer field was already evaluated on the sorted [-L/2,L/2) grid;
% unlike the MF12/Janssen IFFT arrays, it must not receive this rotation.
etaJanssen = etaJanssen(order); phiJanssen = phiJanssen(order);
etaMF12 = etaMF12(order); phiMF12 = phiMF12(order);
Aenv = sum(a(:) .* exp(1i .* (kx(:) - kp) * xPlot), 1);
omegaP = sqrt(g * kp);
etaStokes31 = real((-1 / 8) * kp^2 .* abs(Aenv).^2 .* Aenv .* ...
    exp(1i * kp * xPlot));
phiStokes31 = imag((-3 / 8) * kp * omegaP .* abs(Aenv).^2 .* Aenv .* ...
    exp(1i * kp * xPlot));

focus = abs(xPlot) <= 850;
etaCreamerStats = comparison_stats(etaCreamer, etaMF12, focus);
phiCreamerStats = comparison_stats(phiCreamer, phiMF12, focus);
etaStokesStats = comparison_stats(etaStokes31, etaMF12, focus);
phiStokesStats = comparison_stats(phiStokes31, phiMF12, focus);
completionEta = max(abs(etaJanssen - etaMF12));
completionPhi = max(abs(phiJanssen - phiMF12));
assert(completionEta < 5e-9 && completionPhi < 5e-9, ...
    'broadbandFigure:closureFailure', ...
    'The completed MF12 field must close with Janssen before plotting.');

blue = [0.04, 0.38, 0.68];
green = [0.16, 0.57, 0.34];
magenta = [0.79, 0.18, 0.46];
orange = [0.82, 0.42, 0.08];
fig = figure('Color', 'w', 'Position', [80, 100, 1360, 620]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot(xPlot(focus), etaCreamer(focus), 'Color', green, 'LineWidth', 1.20); hold on;
plot(xPlot(focus), etaJanssen(focus), 'Color', blue, 'LineWidth', 1.55);
plot(xPlot(focus), etaMF12(focus), '--', 'Color', magenta, 'LineWidth', 1.10);
plot(xPlot(focus), etaStokes31(focus), 'Color', orange, 'LineWidth', 1.10);
grid on; xlim([-850, 850]); xlabel('x (m)'); ylabel('\eta_3 (m)');
title(sprintf('Elevation; Creamer/MF12 corr = %.6f', etaCreamerStats.correlation));
legend({'Creamer strict cubic odd field', 'Janssen diagonal action + R', ...
    'completed MF12 canonical t=0', 'narrow-band Stokes approximation'}, ...
    'Location', 'northwest');

nexttile;
plot(xPlot(focus), phiCreamer(focus), 'Color', green, 'LineWidth', 1.20); hold on;
plot(xPlot(focus), phiJanssen(focus), 'Color', blue, 'LineWidth', 1.55);
plot(xPlot(focus), phiMF12(focus), '--', 'Color', magenta, 'LineWidth', 1.10);
plot(xPlot(focus), phiStokes31(focus), 'Color', orange, 'LineWidth', 1.10);
grid on; xlim([-850, 850]); xlabel('x (m)'); ylabel('\phi_{S,3} (m^2/s)');
title(sprintf('Surface potential; Creamer/MF12 corr = %.6f', phiCreamerStats.correlation));
legend({'Creamer strict cubic odd field', 'Janssen diagonal action + R', ...
    'completed MF12 canonical t=0', 'narrow-band Stokes approximation'}, ...
    'Location', 'northwest');

sgtitle(sprintf(['Controlled broad band at t=0: %d modes, ', ...
    'k/k_p=[%.3f, %.3f], \\sigma_k/k_p=%.3f, A k_p=%.3f'], ...
    numel(kx), min(kx)/kp, max(kx)/kp, sigmaK/kp, Akp));

pngPath = fullfile(scriptDir, 'broadband_creamer_janssen_mf12_stokes.png');
exportgraphics(fig, pngPath, 'Resolution', 180);
waveforms = table(xPlot(:), etaCreamer(:), etaJanssen(:), etaMF12(:), ...
    etaStokes31(:), phiCreamer(:), phiJanssen(:), phiMF12(:), ...
    phiStokes31(:), 'VariableNames', {'x_m', 'eta_creamer_m', ...
    'eta_janssen_completed_m', 'eta_mf12_completed_m', 'eta_stokes31_m', ...
    'phi_creamer_m2ps', 'phi_janssen_completed_m2ps', ...
    'phi_mf12_completed_m2ps', 'phi_stokes31_m2ps'});
csvPath = fullfile(scriptDir, 'broadband_creamer_janssen_mf12_stokes.csv');
writetable(waveforms, csvPath);

fprintf('Broad-band Creamer/Janssen/MF12/Stokes comparison\n');
fprintf('  k/kp=[%.6f, %.6f], sigma_k/kp=%.6f, modes=%d\n', ...
    min(kx)/kp, max(kx)/kp, sigmaK/kp, numel(kx));
fprintf('  completed Janssen/MF12 separation {eta,phi} = {%.3e, %.3e}\n', ...
    completionEta, completionPhi);
fprintf('  Creamer/MF12 corr {eta,phi} = {%.8f, %.8f}\n', ...
    etaCreamerStats.correlation, phiCreamerStats.correlation);
fprintf('  Creamer/MF12 scale {eta,phi} = {%.8f, %.8f}\n', ...
    etaCreamerStats.scale, phiCreamerStats.scale);
fprintf('  Stokes/MF12 corr {eta,phi} = {%.8f, %.8f}\n', ...
    etaStokesStats.correlation, phiStokesStats.correlation);
fprintf('  Creamer runtime = %.2f s\n  PNG: %s\n  CSV: %s\n', ...
    creamerRuntime, pngPath, csvPath);

function [etaOdd, phiOdd] = creamer_odd_field(a, kx, x, cfg, g)
etaLinear = sum(a(:) .* cos(kx(:) * x), 1);
separation = creamer_four_phase_separation_1d(etaLinear, x, cfg);
phiLinear = linear_surface_potential(etaLinear, x, g);
etaOdd = separation.eta31;
phiOdd = separation.phi1_total - phiLinear;
end

function [etaOdd, phiOdd] = mf12_odd_field(a, kx, g, h, Lx, Ly, Nx, Ny)
phaseList = (0:7) * pi / 4;
etaHatPhase = complex(zeros(numel(phaseList), Nx));
phiHatPhase = complex(zeros(numel(phaseList), Nx));
for phaseIndex = 1:numel(phaseList)
    phase = phaseList(phaseIndex);
    coeffs = mf12_direct_coefficients(3, g, h, a * cos(phase), ...
        a * sin(phase), kx, zeros(size(kx)), 0, 0);
    coeffs = mf12_set_target_free_modes(coeffs, []);
    [eta, phiS, X] = mf12_canonical_t0_surface_deepwater_1d( ...
        coeffs, Lx, Ly, Nx, Ny);
    etaHatPhase(phaseIndex, :) = fft(eta) / Nx;
    phiHatPhase(phaseIndex, :) = fft(phiS) / Nx;
end
weight = exp(-1i .* phaseList(:));
etaOdd = real(ifft(((weight.' * etaHatPhase + ...
    conj(weight).' * etaHatPhase) ./ numel(phaseList)) .* Nx));
phiOdd = real(ifft(((weight.' * phiHatPhase + ...
    conj(weight).' * phiHatPhase) ./ numel(phaseList)) .* Nx));
x = X(1, :);
etaLinear = sum(a(:) .* cos(kx(:) * x), 1);
phiLinear = linear_surface_potential(etaLinear, x, g);
etaOdd = etaOdd - etaLinear;
phiOdd = phiOdd - phiLinear;
end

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

function valuesOut = periodic_fourier_resample(valuesIn, nOut)
nIn = numel(valuesIn);
assert(mod(nIn, 2) == 0 && nOut >= nIn, ...
    'Fourier resampling requires an even input and nOut >= nIn.');
mode = [0:(nIn / 2), (-nIn / 2 + 1):-1];
coefficientsIn = fft(valuesIn) / nIn;
coefficientsIn(nIn / 2 + 1) = 0;
coefficientsOut = complex(zeros(1, nOut));
coefficientsOut(mod(mode, nOut) + 1) = coefficientsIn;
valuesOut = real(ifft(coefficientsOut * nOut));
end
