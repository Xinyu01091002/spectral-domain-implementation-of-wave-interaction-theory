% Resolution scan for the Creamer curve used in the same-spectrum
% Creamer/Janssen/new-MF12 comparison. The entire FFT plan is active at
% every lambda-flow stage so generated second-order modes can source the
% cubic odd-fundamental correction.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

creamerRoot = 'C:\Research\Some Creamer\MATLAB';
addpath(fullfile(creamerRoot, 'core'));
addpath(fullfile(creamerRoot, 'unidirectional'));

g = 9.81;
kp = 0.0279;
kwLeft = 0.004606;
alpha = 8;
kwRight = sqrt(kp^2 / (2 * log(10^alpha)));
Akp = 0.12;
Afocus = Akp / kp;
Lx = 4000;
NxReference = 2048;
dk = 2 * pi / Lx;

kIndex = ceil((kp - 4 * kwLeft) / dk):floor((kp + 4 * kwRight) / dk);
kx = kIndex * dk;
width = kwRight * ones(size(kx));
width(kx < kp) = kwLeft;
shape = exp(-(kx - kp).^2 ./ (2 * width.^2));
keep = shape >= 1e-3;
kx = kx(keep);
shape = shape(keep);
a = Afocus * shape * dk / sum(shape * dk);
assert(numel(a) == 22, 'Expected the established 22-mode spectrum.');

NxValues = [128, 192, 256, 384, 512];
nCases = numel(NxValues);
etaCurves = zeros(nCases, NxReference);
phiCurves = zeros(nCases, NxReference);
maxEta = zeros(nCases, 1);
maxPhi = zeros(nCases, 1);
runtime = zeros(nCases, 1);
inputModeCount = zeros(nCases, 1);
activePlanCount = zeros(nCases, 1);

for caseIndex = 1:nCases
    Nx = NxValues(caseIndex);
    x = (0:Nx-1) .* (Lx / Nx);
    x(x >= Lx / 2) = x(x >= Lx / 2) - Lx;
    x = sort(x);
    etaLinear = sum(a(:) .* cos(kx(:) * x), 1);
    phiLinear = linear_surface_potential(etaLinear, x, g);
    inputModeCount(caseIndex) = nnz(abs(fft(etaLinear) / Nx) > 1e-12);
    assert(inputModeCount(caseIndex) == 44, ...
        'Expected 44 nonzero input FFT modes at Nx=%d.', Nx);

    flowCfg = struct( ...
        'g', g, ...
        'depth_h', inf, ...
        'kernel_model', 'deep_water_1989', ...
        'energy_fraction', 1, ...
        'min_active_modes', Nx, ...
        'max_active_modes', Nx, ...
        'n_lambda_steps', 12, ...
        'n_picard_iters', 4, ...
        'lambda_flow_model', 'canonical_pair', ...
        'preserve_mean', true, ...
        'verbose', false);

    scaleHigh = 0.25;
    scaleLow = 0.125;
    tCase = tic;
    highResult = creamer_four_phase_separation_1d( ...
        scaleHigh * etaLinear, x, flowCfg);
    lowResult = creamer_four_phase_separation_1d( ...
        scaleLow * etaLinear, x, flowCfg);
    runtime(caseIndex) = toc(tCase);
    activeCounts = [cellfun(@(d) d.active_mode_count, highResult.diagnostics), ...
        cellfun(@(d) d.active_mode_count, lowResult.diagnostics)];
    assert(all(activeCounts == Nx), ...
        'Full active plan failed at Nx=%d: %s.', Nx, mat2str(activeCounts));
    activePlanCount(caseIndex) = activeCounts(1);

    etaHigh = highResult.eta1_total - scaleHigh * etaLinear;
    etaLow = lowResult.eta1_total - scaleLow * etaLinear;
    phiHigh = highResult.phi1_total - scaleHigh * phiLinear;
    phiLow = lowResult.phi1_total - scaleLow * phiLinear;
    etaCubic = (32 * etaLow - etaHigh) / (3 * scaleHigh^3);
    phiCubic = (32 * phiLow - phiHigh) / (3 * scaleHigh^3);
    etaCurves(caseIndex, :) = periodic_fourier_resample(etaCubic, NxReference);
    phiCurves(caseIndex, :) = periodic_fourier_resample(phiCubic, NxReference);
    maxEta(caseIndex) = max(abs(etaCurves(caseIndex, :)));
    maxPhi(caseIndex) = max(abs(phiCurves(caseIndex, :)));

    fprintf('Nx=%d: max {eta,phi}={%.10g,%.10g}, runtime=%.3f s\n', ...
        Nx, maxEta(caseIndex), maxPhi(caseIndex), runtime(caseIndex));
end

xReference = (-NxReference/2:NxReference/2-1) .* (Lx / NxReference);
focus = abs(xReference) <= 800;
etaReference = etaCurves(end, :);
phiReference = phiCurves(end, :);
relativeL2Eta = zeros(nCases, 1);
relativeL2Phi = zeros(nCases, 1);
maxDifferenceEta = zeros(nCases, 1);
maxDifferencePhi = zeros(nCases, 1);
for caseIndex = 1:nCases
    etaDifference = etaCurves(caseIndex, :) - etaReference;
    phiDifference = phiCurves(caseIndex, :) - phiReference;
    relativeL2Eta(caseIndex) = norm(etaDifference(focus)) / norm(etaReference(focus));
    relativeL2Phi(caseIndex) = norm(phiDifference(focus)) / norm(phiReference(focus));
    maxDifferenceEta(caseIndex) = max(abs(etaDifference(focus)));
    maxDifferencePhi(caseIndex) = max(abs(phiDifference(focus)));
end

scan = table(NxValues(:), inputModeCount, activePlanCount, maxEta, maxPhi, ...
    relativeL2Eta, relativeL2Phi, maxDifferenceEta, maxDifferencePhi, runtime, ...
    'VariableNames', {'Nx', 'input_nonzero_mode_count', 'active_plan_count', ...
    'max_eta_creamer_cubic_m', 'max_phi_creamer_cubic_m2ps', ...
    'relative_L2_eta_vs_Nx512_focus', 'relative_L2_phi_vs_Nx512_focus', ...
    'max_eta_difference_vs_Nx512_focus_m', ...
    'max_phi_difference_vs_Nx512_focus_m2ps', 'runtime_s'});
csvPath = fullfile(scriptDir, ...
    'creamer_same_spectrum_resolution_scan.csv');
writetable(scan, csvPath);

fig = figure('Color', 'w', 'Position', [80, 80, 1120, 760]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot(NxValues, maxEta, 'o-', 'LineWidth', 1.3, 'MarkerSize', 6);
grid on; xlabel('Creamer full-plan N_x'); ylabel('max |\eta_C^{(3)}| (m)');
xline(168, '--', 'cubic band limit');
nexttile;
plot(NxValues, maxPhi, 'o-', 'LineWidth', 1.3, 'MarkerSize', 6);
grid on; xlabel('Creamer full-plan N_x'); ylabel('max |\phi_{S,C}^{(3)}| (m^2/s)');
xline(168, '--', 'cubic band limit');
nexttile;
semilogy(NxValues(1:end-1), relativeL2Eta(1:end-1), 'o-', ...
    'LineWidth', 1.3, 'MarkerSize', 6);
grid on; xlabel('Creamer full-plan N_x');
ylabel('relative L_2 error vs N_x=512');
title('Elevation convergence on |x|\leq800 m');
nexttile;
semilogy(NxValues(1:end-1), relativeL2Phi(1:end-1), 'o-', ...
    'LineWidth', 1.3, 'MarkerSize', 6);
grid on; xlabel('Creamer full-plan N_x');
ylabel('relative L_2 error vs N_x=512');
title('Potential convergence on |x|\leq800 m');
sgtitle('Creamer same-spectrum resolution scan: full active lambda-flow plan');
pngPath = fullfile(scriptDir, 'creamer_same_spectrum_resolution_scan.png');
exportgraphics(fig, pngPath, 'Resolution', 180);

fprintf('Wrote %s\nWrote %s\n', csvPath, pngPath);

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

function valuesOut = periodic_fourier_resample(valuesIn, nOut)
nIn = numel(valuesIn);
mode = [0:(nIn / 2), (-nIn / 2 + 1):-1];
coefficientsIn = fft(valuesIn) / nIn;
coefficientsIn(nIn / 2 + 1) = 0;
coefficientsOut = complex(zeros(1, nOut));
coefficientsOut(mod(mode, nOut) + 1) = coefficientsIn;
valuesOut = real(ifft(coefficientsOut * nOut));
end
