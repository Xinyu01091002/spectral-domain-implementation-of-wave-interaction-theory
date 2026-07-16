% Compare original resolved Creamer, fixed-spectrum MF12/Janssen R, and Stokes 31.
% The regular MF12 branch is derived from its own deep-water kernels (H=0).
% Stokes 31 is plotted only as an independent narrow-band comparator.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

creamerRoot = 'C:\Research\Some Creamer\MATLAB';
addpath(fullfile(creamerRoot, 'core'));
addpath(fullfile(creamerRoot, 'unidirectional'));

g = 9.81;
kp = 0.0279;
omegaP = sqrt(g * kp);
Akp = 0.12;
alpha = 8;
Nx = 8192;
nActive = 800;
lambdaP = 2 * pi / kp;
x = linspace(-64 * lambdaP, 64 * lambdaP, Nx);

% Original semi-Gaussian and original resolved Creamer configuration.
etaLin = real(Linear_focus_envelope(Akp, alpha, x, 0, 0));
flowCfg = struct('g', g, 'depth_h', inf, 'kernel_model', 'deep_water_1989', ...
    'energy_fraction', 1, 'min_active_modes', nActive, 'max_active_modes', nActive, ...
    'n_lambda_steps', 12, 'n_picard_iters', 4, 'lambda_flow_model', 'canonical_pair', ...
    'preserve_mean', true, 'verbose', false);
out = creamer_four_phase_separation_1d(etaLin, x, flowCfg);
etaCreamer = out.eta1_total - etaLin;
phiCreamer = out.phi1_total - linear_surface_potential(etaLin, x, g);

% Independent deep-water Stokes 31 envelope from the same resolved input.
Aenv = hilbert(etaLin) .* exp(-1i * kp * x);
etaStokes31 = real((-1/8) * kp^2 .* abs(Aenv).^2 .* Aenv .* exp(1i * kp * x));
phiStokes31 = imag((-3/8) * kp * omegaP .* abs(Aenv).^2 .* Aenv .* exp(1i * kp * x));

% MF12/Janssen R uses a grid-aligned carrier-band representation of the same
% nominal semi-Gaussian input. It does not use Stokes or Creamer data.
Lx = Nx * mean(diff(x));
dk = 2 * pi / Lx;
kwLeft = 0.004606;
kwRight = sqrt(kp^2 / (2 * log(10^alpha)));
kIndex = ceil((kp - 4 * kwLeft) / dk):floor((kp + 4 * kwRight) / dk);
kx = kIndex * dk;
width = kwRight * ones(size(kx));
width(kx < kp) = kwLeft;
shape = exp(-(kx - kp).^2 ./ (2 * width.^2));
keep = shape >= 1e-3;
kx = kx(keep);
shape = shape(keep);
a = (Akp / kp) * shape * dk / sum(shape * dk);
regularCoeffs = struct('g', g, 'a', a, 'b', zeros(size(a)), ...
    'kx', kx, 'ky', zeros(size(kx)));
[etaRRaw, phiRRaw, xR] = ...
    janssen_deepwater_regular_subharmonic_spectral_1d(regularCoeffs, Lx, Nx, 0);
xR(xR > Lx / 2) = xR(xR > Lx / 2) - Lx;
[xR, orderR] = sort(xR);
etaR = interp1(xR, etaRRaw(orderR).', x, 'linear', 0);
phiR = interp1(xR, phiRRaw(orderR).', x, 'linear', 0);

focus = abs(x / lambdaP) <= 4;
fig = figure('Color', 'w', 'Position', [80, 80, 1220, 820]);
subplot(2, 1, 1);
plot(x(focus) / lambdaP, etaR(focus), 'Color', [0.04 0.38 0.56], 'LineWidth', 1.20); hold on;
plot(x(focus) / lambdaP, etaCreamer(focus), 'Color', [0.22 0.58 0.18], 'LineWidth', 1.15);
plot(x(focus) / lambdaP, etaStokes31(focus), 'Color', [0.80 0.22 0.12], 'LineWidth', 1.05);
grid on; ylabel('\eta^{(3)} (m)');
legend({'MF12/Janssen fixed-spectrum R (H=0)', ...
    'original Creamer: four-phase first harmonic - input', ...
    'deep-water narrow-band Stokes \eta_{31}'}, 'Location', 'northwest');
title('Third-order elevation comparison');

subplot(2, 1, 2);
plot(x(focus) / lambdaP, phiR(focus), 'Color', [0.04 0.38 0.56], 'LineWidth', 1.20); hold on;
plot(x(focus) / lambdaP, phiCreamer(focus), 'Color', [0.22 0.58 0.18], 'LineWidth', 1.15);
plot(x(focus) / lambdaP, phiStokes31(focus), 'Color', [0.80 0.22 0.12], 'LineWidth', 1.05);
grid on; xlabel('x / \lambda_p'); ylabel('\phi_S^{(3)} (m^2/s)');
legend({'MF12/Janssen fixed-spectrum R (H=0)', ...
    'original Creamer: four-phase first harmonic - input', ...
    'deep-water narrow-band Stokes \psi_{31}'}, 'Location', 'northwest');
title('Third-order canonical surface-potential comparison');

sgtitle(sprintf(['Deep-water original semi-Gaussian: A k_p=%.3f, \\alpha=%g, ', ...
    'N_x=%d, Creamer active modes=%d, regular MF12 modes=%d'], ...
    Akp, alpha, Nx, nActive, numel(a)));

pngPath = fullfile(scriptDir, 'original_creamer_vs_janssen_regular_vs_stokes31_pair.png');
exportgraphics(fig, pngPath, 'Resolution', 180);

results = table(max(abs(etaR)), max(abs(etaCreamer)), max(abs(etaStokes31)), ...
    max(abs(phiR)), max(abs(phiCreamer)), max(abs(phiStokes31)), ...
    'VariableNames', {'max_eta_regular_R', 'max_eta_creamer', 'max_eta_stokes31', ...
    'max_phi_regular_R', 'max_phi_creamer', 'max_phi_stokes31'});
csvPath = fullfile(scriptDir, 'original_creamer_vs_janssen_regular_vs_stokes31_pair.csv');
writetable(results, csvPath);

fprintf('Resolved Creamer versus Janssen regular R versus Stokes 31\n');
fprintf('  Creamer active modes=%d, regular MF12 modes=%d\n', ...
    out.diagnostics{1}.active_mode_count, numel(a));
fprintf('  max |eta| {R,Creamer,Stokes31} = {%.10g, %.10g, %.10g} m\n', ...
    max(abs(etaR)), max(abs(etaCreamer)), max(abs(etaStokes31)));
fprintf('  max |phi| {R,Creamer,Stokes31} = {%.10g, %.10g, %.10g} m^2/s\n', ...
    max(abs(phiR)), max(abs(phiCreamer)), max(abs(phiStokes31)));
fprintf('  PNG: %s\n', pngPath);
fprintf('  CSV: %s\n', csvPath);

function phi = linear_surface_potential(eta, x, g)
N = numel(eta);
L = N * mean(diff(x));
mode = [0:(N/2), (-N/2 + 1):-1];
k = (2 * pi / L) * mode;
etaHat = fft(eta) / N;
phiHat = zeros(size(etaHat));
positive = k > 0;
negative = k < 0;
phiHat(positive) = -1i * sqrt(g ./ k(positive)) .* etaHat(positive);
phiHat(negative) = 1i * sqrt(g ./ abs(k(negative))) .* etaHat(negative);
phi = real(ifft(phiHat * N));
end
