% Reproduce the original deep-water Creamer eta31 case at its resolved
% semi-Gaussian input spectrum, then compare its four-phase odd-fundamental
% correction with the deep-water narrow-band Stokes eta31/psi31 pair.
%
% This deliberately uses the original Linear_focus_envelope input and its
% 800-mode active-spectrum floor.  It is a resolution check, not a fit: the
% Stokes coefficients below are fixed independently of the Creamer result.

scriptDir = fileparts(mfilename('fullpath'));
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
lambdaP = 2*pi / kp;
x = linspace(-64 * lambdaP, 64 * lambdaP, Nx);

% This is the historical semi-Gaussian generator: kwLeft=0.004606 m^-1,
% with the original right-side alpha=8 construction.
etaLin = real(Linear_focus_envelope(Akp, alpha, x, 0, 0));

flowCfg = struct('g', g, 'depth_h', inf, 'kernel_model', 'deep_water_1989', ...
    'energy_fraction', 1, 'min_active_modes', nActive, ...
    'max_active_modes', nActive, 'n_lambda_steps', 12, ...
    'n_picard_iters', 4, 'lambda_flow_model', 'canonical_pair', ...
    'preserve_mean', true, 'verbose', false);
tCreamer = tic;
out = creamer_four_phase_separation_1d(etaLin, x, flowCfg);
runtimeS = toc(tCreamer);

etaCreamer31 = out.eta1_total - etaLin;
phiLin = linear_surface_potential(etaLin, x, g);
phiCreamer31 = out.phi1_total - phiLin;

% The analytic carrier envelope is obtained from the same resolved input.
Aenv = hilbert(etaLin) .* exp(-1i * kp * x);
etaStokes31 = real((-1/8) * kp^2 .* abs(Aenv).^2 .* Aenv .* exp(1i * kp * x));
phiStokes31 = imag((-3/8) * kp * omegaP .* abs(Aenv).^2 .* Aenv .* exp(1i * kp * x));

focus = abs(x) <= 4 * lambdaP;
etaR = corrcoef(etaCreamer31(focus), etaStokes31(focus));
phiR = corrcoef(phiCreamer31(focus), phiStokes31(focus));
etaScale = dot(etaCreamer31(focus), etaStokes31(focus)) / dot(etaStokes31(focus), etaStokes31(focus));
phiScale = dot(phiCreamer31(focus), phiStokes31(focus)) / dot(phiStokes31(focus), phiStokes31(focus));

fig = figure('Color', 'w', 'Position', [80, 80, 1220, 820]);
subplot(2, 1, 1);
plot(x/lambdaP, etaCreamer31, 'Color', [0.22 0.58 0.18], 'LineWidth', 1.25); hold on;
plot(x/lambdaP, etaStokes31, 'Color', [0.80 0.22 0.12], 'LineWidth', 1.10);
grid on; xlim([-4, 4]); ylabel('\eta_{31} (m)');
legend({'original Creamer: four-phase first harmonic - input', ...
    'deep-water narrow-band Stokes'}, 'Location', 'northwest');
title('Resolved third-order subharmonic elevation');

subplot(2, 1, 2);
plot(x/lambdaP, phiCreamer31, 'Color', [0.22 0.58 0.18], 'LineWidth', 1.25); hold on;
plot(x/lambdaP, phiStokes31, 'Color', [0.80 0.22 0.12], 'LineWidth', 1.10);
grid on; xlim([-4, 4]); xlabel('x / \lambda_p'); ylabel('\phi_{S,31} (m^2/s)');
legend({'original Creamer: four-phase first harmonic - input', ...
    'deep-water narrow-band Stokes'}, 'Location', 'northwest');
title('Resolved third-order canonical surface-potential correction');
sgtitle(sprintf(['Deep-water original semi-Gaussian: A k_p=%.3f, \\alpha=%g, ', ...
    'N_x=%d, active modes=%d, k_p h=\\infty'], Akp, alpha, Nx, nActive));

pngPath = fullfile(scriptDir, 'original_creamer_vs_stokes31_resolved_pair.png');
exportgraphics(fig, pngPath, 'Resolution', 180);

fprintf('Wrote %s\n', pngPath);
fprintf('Creamer runtime %.3f s; active modes %d.\n', runtimeS, out.diagnostics{1}.active_mode_count);
fprintf('max |Creamer eta31| = %.12g m; max |Creamer phi31| = %.12g m^2/s\n', ...
    max(abs(etaCreamer31)), max(abs(phiCreamer31)));
fprintf('Creamer/Stokes corr {eta,phi} = {%.10g, %.10g}; scale = {%.10g, %.10g}\n', ...
    etaR(1, 2), phiR(1, 2), etaScale, phiScale);

function phi = linear_surface_potential(eta, x, g)
N = numel(eta);
L = N * mean(diff(x));
mode = [0:(N/2), (-N/2 + 1):-1];
k = (2*pi/L) * mode;
etaHat = fft(eta) / N;
phiHat = zeros(size(etaHat));
positive = k > 0;
negative = k < 0;
phiHat(positive) = -1i * sqrt(g ./ k(positive)) .* etaHat(positive);
phiHat(negative) = 1i * sqrt(g ./ abs(k(negative))) .* etaHat(negative);
phi = real(ifft(phiHat * N));
end
