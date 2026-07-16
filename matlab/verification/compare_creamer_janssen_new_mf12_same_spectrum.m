% Compare Creamer, Janssen R, and the new canonical-t0 MF12 construction.
% All three calculations use the same 22-mode deep-water unidirectional
% semi-Gaussian spectrum at t=0. Creamer's odd-fundamental correction is
% reduced to its cubic part by a low-amplitude Richardson extrapolation.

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
alpha = 8;
kwRight = sqrt(kp^2 / (2 * log(10^alpha)));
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
b = zeros(size(a));
assert(numel(a) == 22, 'Expected the established 22-mode comparison spectrum.');

coeffs = mf12_direct_coefficients(3, g, h, a, b, kx, ky, 0, 0);
coeffs = mf12_set_target_free_modes(coeffs, []);
[~, ~, X, ~, mf12Parts] = mf12_canonical_t0_surface_deepwater_1d( ...
    coeffs, Lx, Ly, Nx, Ny);
[etaJanssen, phiJanssen, xJanssen] = ...
    janssen_deepwater_regular_subharmonic_spectral_1d(coeffs, Lx, Nx, 0);

etaNewMF12 = reshape(mf12Parts.eta_regular_third_difference, 1, []);
phiNewMF12 = reshape(mf12Parts.phi_regular_third_difference, 1, []);
etaJanssen = reshape(etaJanssen, 1, []);
phiJanssen = reshape(phiJanssen, 1, []);
xGrid = X(1, :);
assert(max(abs(xGrid - xJanssen)) < 1e-12, 'MF12 and Janssen grids differ.');
assert(max(abs(etaNewMF12 - etaJanssen)) < 1e-12, ...
    'New MF12 and Janssen elevation sectors do not coincide.');
assert(max(abs(phiNewMF12 - phiJanssen)) < 1e-12, ...
    'New MF12 and Janssen potential sectors do not coincide.');

% Center the periodic grid before passing the exactly grid-aligned linear
% field to Creamer. The input cosine amplitudes are the same a and kx used
% by MF12/Janssen; no fitted or re-sampled spectrum is introduced.
x = xGrid;
x(x >= Lx / 2) = x(x >= Lx / 2) - Lx;
[x, ordering] = sort(x);
etaNewMF12 = etaNewMF12(ordering);
phiNewMF12 = phiNewMF12(ordering);
etaJanssen = etaJanssen(ordering);
phiJanssen = phiJanssen(ordering);
% Creamer's lambda flow must retain generated second-order modes so that
% they can source the cubic odd-fundamental sector at later RK stages. A
% 256-point full active plan resolves every cubic output (|mode| <= 84)
% from the input band (mode indices 7:28), after which the cubic result is
% Fourier-interpolated to the common 2048-point plotting grid.
NxCreamer = 256;
xCreamer = (0:NxCreamer-1) .* (Lx / NxCreamer);
xCreamer(xCreamer >= Lx / 2) = xCreamer(xCreamer >= Lx / 2) - Lx;
xCreamer = sort(xCreamer);
etaLinearCreamer = sum(a(:) .* cos(kx(:) * xCreamer), 1);
phiLinearCreamer = linear_surface_potential(etaLinearCreamer, xCreamer, g);
inputModeCount = nnz(abs(fft(etaLinearCreamer) / NxCreamer) > 1e-12);
assert(inputModeCount == 2 * numel(a), ...
    'The Creamer input does not contain exactly 22 positive/negative mode pairs.');

activePlanCount = NxCreamer;
flowCfg = struct( ...
    'g', g, ...
    'depth_h', inf, ...
    'kernel_model', 'deep_water_1989', ...
    'energy_fraction', 1, ...
    'min_active_modes', activePlanCount, ...
    'max_active_modes', activePlanCount, ...
    'n_lambda_steps', 12, ...
    'n_picard_iters', 4, ...
    'lambda_flow_model', 'canonical_pair', ...
    'preserve_mean', true, ...
    'verbose', false);

tCreamer = tic;
scaleHigh = 0.25;
scaleLow = 0.125;
creamerHigh = creamer_four_phase_separation_1d( ...
    scaleHigh * etaLinearCreamer, xCreamer, flowCfg);
creamerLow = creamer_four_phase_separation_1d( ...
    scaleLow * etaLinearCreamer, xCreamer, flowCfg);
creamerRuntime = toc(tCreamer);

highActiveCounts = cellfun(@(d) d.active_mode_count, creamerHigh.diagnostics);
lowActiveCounts = cellfun(@(d) d.active_mode_count, creamerLow.diagnostics);
assert(all(highActiveCounts == activePlanCount), ...
    'Unexpected high-scale Creamer active-mode counts: %s.', ...
    mat2str(highActiveCounts));
assert(all(lowActiveCounts == activePlanCount), ...
    'Unexpected low-scale Creamer active-mode counts: %s.', ...
    mat2str(lowActiveCounts));

etaCreamerHighCoarse = ...
    creamerHigh.eta1_total - scaleHigh * etaLinearCreamer;
phiCreamerHighCoarse = ...
    creamerHigh.phi1_total - scaleHigh * phiLinearCreamer;
etaCreamerLowCoarse = ...
    creamerLow.eta1_total - scaleLow * etaLinearCreamer;
phiCreamerLowCoarse = ...
    creamerLow.phi1_total - scaleLow * phiLinearCreamer;

% If C(s)=s^3*C3+s^5*C5+..., the expression below removes C5 and
% returns the full-amplitude C3 coefficient up to seventh-order remnants.
etaCreamerCubicCoarse = (32 * etaCreamerLowCoarse - ...
    etaCreamerHighCoarse) / (3 * scaleHigh^3);
phiCreamerCubicCoarse = (32 * phiCreamerLowCoarse - ...
    phiCreamerHighCoarse) / (3 * scaleHigh^3);
etaCreamerCubic = periodic_fourier_resample(etaCreamerCubicCoarse, Nx);
phiCreamerCubic = periodic_fourier_resample(phiCreamerCubicCoarse, Nx);
etaCreamerHigh = periodic_fourier_resample(etaCreamerHighCoarse, Nx);
phiCreamerHigh = periodic_fourier_resample(phiCreamerHighCoarse, Nx);

focus = abs(x) <= 800;
etaStats = comparison_stats(etaCreamerCubic, etaNewMF12, focus);
phiStats = comparison_stats(phiCreamerCubic, phiNewMF12, focus);
etaJMResidual = max(abs(etaNewMF12 - etaJanssen));
phiJMResidual = max(abs(phiNewMF12 - phiJanssen));

blue = [0.04, 0.38, 0.68];
green = [0.16, 0.57, 0.34];
magenta = [0.79, 0.18, 0.46];
grey = [0.30, 0.30, 0.30];

fig = figure('Color', 'w', 'Position', [70, 70, 1280, 900]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot(x(focus), etaCreamerCubic(focus), 'Color', green, 'LineWidth', 1.25); hold on;
plot(x(focus), etaJanssen(focus), 'Color', blue, 'LineWidth', 1.55);
plot(x(focus), etaNewMF12(focus), '--', 'Color', magenta, 'LineWidth', 1.10);
grid on; xlim([-800, 800]); ylabel('\eta^{(3)} (m)');
title('Elevation');
legend({'Creamer H3 flow: strict cubic odd-fundamental', 'Janssen regular R', ...
    'new MF12 canonical-t0 R'}, 'Location', 'northwest');

nexttile;
plot(x(focus), phiCreamerCubic(focus), 'Color', green, 'LineWidth', 1.25); hold on;
plot(x(focus), phiJanssen(focus), 'Color', blue, 'LineWidth', 1.55);
plot(x(focus), phiNewMF12(focus), '--', 'Color', magenta, 'LineWidth', 1.10);
grid on; xlim([-800, 800]); ylabel('\phi_S^{(3)} (m^2/s)');
title('Surface potential');
legend({'Creamer H3 flow: strict cubic odd-fundamental', 'Janssen regular R', ...
    'new MF12 canonical-t0 R'}, 'Location', 'northwest');

nexttile;
plot(x(focus), etaCreamerCubic(focus) - etaNewMF12(focus), ...
    'Color', grey, 'LineWidth', 1.15);
grid on; xlim([-800, 800]); xlabel('x (m)');
ylabel('Creamer - new MF12 (m)');
title(sprintf(['Creamer minus new MF12; corr=%.4f, scale=%.4f\n', ...
    'Janssen-new MF12 max residual %.2e m'], ...
    etaStats.correlation, etaStats.scale, etaJMResidual));

nexttile;
plot(x(focus), phiCreamerCubic(focus) - phiNewMF12(focus), ...
    'Color', grey, 'LineWidth', 1.15);
grid on; xlim([-800, 800]); xlabel('x (m)');
ylabel('Creamer - new MF12 (m^2/s)');
title(sprintf(['Creamer minus new MF12; corr=%.4f, scale=%.4f\n', ...
    'Janssen-new MF12 max residual %.2e m^2/s'], ...
    phiStats.correlation, phiStats.scale, phiJMResidual));

sgtitle(sprintf(['Same 22-mode deep-water unidirectional group at t=0: ', ...
    'k_p=%.4f m^{-1}, A k_p=%.3f'], kp, Akp));

pngPath = fullfile(scriptDir, 'creamer_janssen_new_mf12_same_spectrum.png');
exportgraphics(fig, pngPath, 'Resolution', 180);

waveforms = table(x(:), etaCreamerCubic(:), etaJanssen(:), etaNewMF12(:), ...
    phiCreamerCubic(:), phiJanssen(:), phiNewMF12(:), ...
    etaCreamerHigh(:), phiCreamerHigh(:), ...
    'VariableNames', {'x_m', 'eta_creamer_cubic_m', 'eta_janssen_R_m', ...
    'eta_new_mf12_R_m', 'phi_creamer_cubic_m2ps', 'phi_janssen_R_m2ps', ...
    'phi_new_mf12_R_m2ps', 'eta_creamer_scale025_odd_m', ...
    'phi_creamer_scale025_odd_m2ps'});
csvPath = fullfile(scriptDir, 'creamer_janssen_new_mf12_same_spectrum.csv');
writetable(waveforms, csvPath);

summary = table(numel(a), inputModeCount, activePlanCount, ...
    max(abs(etaCreamerCubic)), ...
    max(abs(etaJanssen)), max(abs(etaNewMF12)), ...
    max(abs(phiCreamerCubic)), max(abs(phiJanssen)), ...
    max(abs(phiNewMF12)), etaStats.correlation, phiStats.correlation, ...
    etaStats.scale, phiStats.scale, etaJMResidual, phiJMResidual, ...
    creamerRuntime, ...
    'VariableNames', {'primary_mode_count', 'creamer_input_nonzero_mode_count', ...
    'creamer_active_plan_count', ...
    'max_eta_creamer_cubic_m', 'max_eta_janssen_R_m', ...
    'max_eta_new_mf12_R_m', 'max_phi_creamer_cubic_m2ps', ...
    'max_phi_janssen_R_m2ps', 'max_phi_new_mf12_R_m2ps', ...
    'eta_creamer_newmf12_correlation_focus', ...
    'phi_creamer_newmf12_correlation_focus', ...
    'eta_creamer_on_newmf12_scale_focus', ...
    'phi_creamer_on_newmf12_scale_focus', ...
    'max_eta_janssen_newmf12_residual_m', ...
    'max_phi_janssen_newmf12_residual_m2ps', ...
    'creamer_two_amplitude_runtime_s'});
summaryPath = fullfile(scriptDir, ...
    'creamer_janssen_new_mf12_same_spectrum_summary.csv');
writetable(summary, summaryPath);

fprintf('Creamer/Janssen/new-MF12 same-spectrum comparison\n');
fprintf('  primary modes=%d, Creamer input/active-plan modes={%d,%d}\n', ...
    numel(a), inputModeCount, activePlanCount);
fprintf('  max |eta| {Creamer cubic,Janssen,new MF12} = {%.10g, %.10g, %.10g} m\n', ...
    max(abs(etaCreamerCubic)), max(abs(etaJanssen)), max(abs(etaNewMF12)));
fprintf('  max |phi| {Creamer cubic,Janssen,new MF12} = {%.10g, %.10g, %.10g} m^2/s\n', ...
    max(abs(phiCreamerCubic)), max(abs(phiJanssen)), max(abs(phiNewMF12)));
fprintf('  Creamer/new-MF12 focus corr {eta,phi} = {%.10g, %.10g}\n', ...
    etaStats.correlation, phiStats.correlation);
fprintf('  Creamer/new-MF12 focus scale {eta,phi} = {%.10g, %.10g}\n', ...
    etaStats.scale, phiStats.scale);
fprintf('  Janssen/new-MF12 max residual {eta,phi} = {%.3e, %.3e}\n', ...
    etaJMResidual, phiJMResidual);
fprintf('  Creamer two-amplitude runtime = %.3f s\n', creamerRuntime);
fprintf('  PNG: %s\n  CSV: %s\n  summary: %s\n', pngPath, csvPath, summaryPath);

function phi = linear_surface_potential(eta, x, g)
N = numel(eta);
dx = mean(diff(x));
L = N * dx;
mode = [0:(N / 2), (-N / 2 + 1):-1];
k = (2 * pi / L) * mode;
etaHat = fft(eta) / N;
phiHat = zeros(size(etaHat));
positive = k > 0;
phiHat(positive) = -1i * sqrt(g ./ k(positive)) .* etaHat(positive);
negative = k < 0;
phiHat(negative) = 1i * sqrt(g ./ abs(k(negative))) .* etaHat(negative);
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
    'Fourier resampling expects an even input length and nOut >= nIn.');
mode = [0:(nIn / 2), (-nIn / 2 + 1):-1];
coefficientsIn = fft(valuesIn) / nIn;
% The cubic band is strictly below the coarse-grid Nyquist mode. Removing
% round-off there avoids the even-grid Nyquist splitting ambiguity.
coefficientsIn(nIn / 2 + 1) = 0;
coefficientsOut = complex(zeros(1, nOut));
indicesOut = mod(mode, nOut) + 1;
coefficientsOut(indicesOut) = coefficientsIn;
valuesOut = real(ifft(coefficientsOut * nOut));
end
