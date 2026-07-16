% Compare the original MATLAB Creamer canonical-pair flow with retained MF12
% targets and the deep-water narrow-band Stokes third-order pair.
% No Stokes coefficient is used to calibrate either MF12 or Creamer.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

creamerRoot = 'C:\Research\Some Creamer\MATLAB';
addpath(fullfile(creamerRoot, 'core'));
addpath(fullfile(creamerRoot, 'unidirectional'));

g = 9.81;
kp = 0.0279;
h = 100 / kp;
kwLeft = 0.004606 / 2;
alpha = 8;
kwRight = sqrt(kp^2 / (2 * log(10^alpha))) / 2;
Akp = 0.12;
Afocus = Akp / kp;
Lx = 8000;
Ly = 100;
Nx = 4096;
Ny = 1;
dk = 2*pi / Lx;

kIndex = ceil((kp - 4*kwLeft) / dk):floor((kp + 4*kwRight) / dk);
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

coeffs = mf12_direct_coefficients(3, g, h, a, zeros(size(a)), kx, ky, 0, 0);
coeffs.third_order_subharmonic_mode = 'skip';
[etaSkip, phiSkip, X] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, 0);
targetFree = finite_target_catalogue(a, kx, ky, -0.5 * kp^2);
omegaP = sqrt(g * kp);
targetFree.pC = -3 * omegaP / kp .* sign(targetFree.kx) .* targetFree.hC;
targetFree.pS = -3 * omegaP / kp .* sign(targetFree.kx) .* targetFree.hS;
coeffs = mf12_set_target_free_modes(coeffs, targetFree);
[etaTarget, phiTarget] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, 0);

x = X(1, :);
x(x > Lx/2) = x(x > Lx/2) - Lx;
[x, order] = sort(x);
etaMF12 = etaTarget(1, order) - etaSkip(1, order);
phiMF12 = phiTarget(1, order) - phiSkip(1, order);
etaLin = sum(a(:) .* cos(-kx(:) * x), 1);

% Original Creamer MATLAB canonical-pair flow.  Use its native four-phase
% first-harmonic subtraction directly: first-harmonic output minus input.
flowCfg = struct('g', g, 'depth_h', inf, 'kernel_model', 'deep_water_1989', ...
    'energy_fraction', 1, 'max_active_modes', 2*numel(a), ...
    'n_lambda_steps', 12, 'lambda_flow_model', 'canonical_pair', ...
    'preserve_mean', true, 'verbose', false);
tCreamer = tic;
[etaCreamer3, phiCreamer3, creamerDiag] = original_creamer_first_harmonic_difference(etaLin, x, flowCfg, g);
creamerRuntime = toc(tCreamer);

Aenv = sum(a(:) .* exp(1i * (kx(:) - kp) * x), 1);
etaStokes = real((-1/8) * kp^2 .* abs(Aenv).^2 .* Aenv .* exp(1i * kp * x));
phiStokes = imag((-3/8) * kp * omegaP .* abs(Aenv).^2 .* Aenv .* exp(1i * kp * x));

focus = abs(x) <= 250;
stats = pair_stats(etaMF12, phiMF12, etaStokes, phiStokes, focus);
creamerStats = pair_stats(etaCreamer3, phiCreamer3, etaStokes, phiStokes, focus);

fig = figure('Color', 'w', 'Position', [80, 80, 1220, 820]);
subplot(2, 1, 1);
plot(x, etaMF12, 'Color', [0.04 0.38 0.56], 'LineWidth', 1.20); hold on;
plot(x, etaCreamer3, 'Color', [0.22 0.58 0.18], 'LineWidth', 1.15);
plot(x, etaStokes, 'Color', [0.80 0.22 0.12], 'LineWidth', 1.05);
grid on; xlim([-800, 800]); ylabel('\eta^{(3)} (m)');
legend({'retained MF12 target pair', 'original Creamer: four-phase first harmonic - input', ...
    'deep-water narrow-band Stokes \eta_{31}'}, 'Location', 'northwest');
title('Third-order subharmonic / odd-fundamental elevation');

subplot(2, 1, 2);
plot(x, phiMF12, 'Color', [0.04 0.38 0.56], 'LineWidth', 1.20); hold on;
plot(x, phiCreamer3, 'Color', [0.22 0.58 0.18], 'LineWidth', 1.15);
plot(x, phiStokes, 'Color', [0.80 0.22 0.12], 'LineWidth', 1.05);
grid on; xlim([-800, 800]); xlabel('x (m)'); ylabel('\phi_S^{(3)} (m^2/s)');
legend({'retained MF12 target pair', 'original Creamer: four-phase first harmonic - input', ...
    'deep-water narrow-band Stokes \psi_{31}'}, 'Location', 'northwest');
title('Canonical surface-potential pair');
sgtitle(sprintf('Deep-water narrow group: k_p h=100, k_w=%.4f m^{-1}, A k_p=%.3f, N=%d', ...
    kwLeft, Akp, numel(a)));

pngPath = fullfile(scriptDir, 'original_creamer_vs_retained_mf12_vs_stokes31_pair.png');
exportgraphics(fig, pngPath, 'Resolution', 180);

fprintf('Wrote %s\n', pngPath);
fprintf('Original Creamer runtime %.3f s; active modes per phase %d.\n', ...
    creamerRuntime, creamerDiag.active_modes);
fprintf('MF12/Stokes corr {eta,phi} = {%.8g, %.8g}; scale = {%.8g, %.8g}\n', ...
    stats.etaCorr, stats.phiCorr, stats.etaScale, stats.phiScale);
fprintf('Creamer/Stokes corr {eta,phi} = {%.8g, %.8g}; scale = {%.8g, %.8g}\n', ...
    creamerStats.etaCorr, creamerStats.phiCorr, creamerStats.etaScale, creamerStats.phiScale);
fprintf('max |Creamer first-harmonic difference| {eta,phi} = {%.8g, %.8g}\n', ...
    max(abs(etaCreamer3)), max(abs(phiCreamer3)));

function [eta31, phi31, diag] = original_creamer_first_harmonic_difference(etaLin, x, cfg, g)
out = creamer_four_phase_separation_1d(etaLin, x, cfg);
phiLin = linear_surface_potential(etaLin, x, g);
eta31 = out.eta1_total - etaLin;
phi31 = out.phi1_total - phiLin;
diag.active_modes = out.diagnostics{1}.active_mode_count;
end

function phi = linear_surface_potential(eta, x, g)
N = numel(eta);
dx = mean(diff(x));
L = N * dx;
mode = [0:(N/2), (-N/2 + 1):-1];
k = (2*pi/L) * mode;
etaHat = fft(eta) / N;
phiHat = zeros(size(etaHat));
positive = k > 0;
phiHat(positive) = -1i * sqrt(g ./ k(positive)) .* etaHat(positive);
negative = k < 0;
phiHat(negative) = 1i * sqrt(g ./ abs(k(negative))) .* etaHat(negative);
phi = real(ifft(phiHat * N));
end

function out = pair_stats(etaA, phiA, etaB, phiB, focus)
etaR = corrcoef(etaA(focus), etaB(focus));
phiR = corrcoef(phiA(focus), phiB(focus));
out.etaCorr = etaR(1, 2);
out.phiCorr = phiR(1, 2);
out.etaScale = dot(etaA(focus), etaB(focus)) / dot(etaB(focus), etaB(focus));
out.phiScale = dot(phiA(focus), phiB(focus)) / dot(phiB(focus), phiB(focus));
end

function targetFree = finite_target_catalogue(a, kx, ky, scale)
N = numel(a);
tfKx = [];
tfKy = [];
tfHC = [];
for n = 1:N
    for m = (n + 1):N
        tfKx(end + 1) = kx(n) - 2*kx(m); %#ok<AGROW>
        tfKy(end + 1) = ky(n) - 2*ky(m); %#ok<AGROW>
        tfHC(end + 1) = scale * a(n) * a(m)^2; %#ok<AGROW>
        tfKx(end + 1) = 2*kx(n) - kx(m); %#ok<AGROW>
        tfKy(end + 1) = 2*ky(n) - ky(m); %#ok<AGROW>
        tfHC(end + 1) = scale * a(n)^2 * a(m); %#ok<AGROW>
    end
end
for n = 1:N
    for m = (n + 1):N
        for signM = [1, -1]
            for p = (m + 1):N
                for signP = [1, -1]
                    if signM == 1 && signP == 1
                        continue;
                    end
                    tfKx(end + 1) = kx(n) + signM*kx(m) + signP*kx(p); %#ok<AGROW>
                    tfKy(end + 1) = ky(n) + signM*ky(m) + signP*ky(p); %#ok<AGROW>
                    tfHC(end + 1) = scale * a(n) * a(m) * a(p); %#ok<AGROW>
                end
            end
        end
    end
end
keep = hypot(tfKx, tfKy) > 1e-12;
targetFree.kx = tfKx(keep);
targetFree.ky = tfKy(keep);
targetFree.hC = tfHC(keep);
targetFree.hS = zeros(size(targetFree.hC));
end
