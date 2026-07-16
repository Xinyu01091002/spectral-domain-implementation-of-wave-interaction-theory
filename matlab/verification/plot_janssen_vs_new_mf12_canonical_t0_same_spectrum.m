% Same-spectrum t=0 comparison: Janssen regular R versus the new MF12
% canonical-t0 wrapper. Creamer is intentionally not plotted here.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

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

coeffs = mf12_direct_coefficients(3, g, h, a, zeros(size(a)), kx, ky, 0, 0);
coeffs = mf12_set_target_free_modes(coeffs, []);
[~, ~, X, ~, canonicalParts] = mf12_canonical_t0_surface_deepwater_1d( ...
    coeffs, Lx, Ly, Nx, Ny);
[etaJanssen, phiJanssen, xJanssen] = ...
    janssen_deepwater_regular_subharmonic_spectral_1d(coeffs, Lx, Nx, 0);

etaMF12 = reshape(canonicalParts.eta_regular_third_difference, 1, []);
phiMF12 = reshape(canonicalParts.phi_regular_third_difference, 1, []);
etaJanssen = reshape(etaJanssen, 1, []);
phiJanssen = reshape(phiJanssen, 1, []);
x = X(1, :);
assert(max(abs(x - xJanssen)) < 1e-12, 'Grid mismatch.');

etaResidual = etaMF12 - etaJanssen;
phiResidual = phiMF12 - phiJanssen;
etaResidualMax = max(abs(etaResidual));
phiResidualMax = max(abs(phiResidual));

x(x >= Lx / 2) = x(x >= Lx / 2) - Lx;
[x, ordering] = sort(x);
etaJanssen = etaJanssen(ordering);
phiJanssen = phiJanssen(ordering);
etaMF12 = etaMF12(ordering);
phiMF12 = phiMF12(ordering);
omegaP = sqrt(g * kp);
Aenv = sum(a(:) .* exp(1i .* (kx(:) - kp) * x), 1);
etaStokes31 = real((-1 / 8) * kp^2 .* abs(Aenv).^2 .* Aenv .* exp(1i * kp * x));
phiStokes31 = imag((-3 / 8) * kp * omegaP .* abs(Aenv).^2 .* Aenv .* exp(1i * kp * x));
window = abs(x) <= 800;

fig = figure('Color', 'w', 'Position', [100, 100, 1240, 610]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot(x(window), etaJanssen(window), 'Color', [0.04 0.38 0.68], ...
    'LineWidth', 1.65); hold on;
plot(x(window), etaMF12(window), '--', 'Color', [0.78 0.18 0.46], ...
    'LineWidth', 1.15);
plot(x(window), etaStokes31(window), 'Color', [0.82 0.42 0.08], ...
    'LineWidth', 1.10);
grid on; xlim([-800, 800]); xlabel('x (m)'); ylabel('\eta_{3,diff} (m)');
title(sprintf('Elevation; max |new MF12 - Janssen| = %.1e m', etaResidualMax));
legend({'Janssen regular R', 'new MF12 canonical t=0', ...
    'narrow-band Stokes \eta_{31}'}, 'Location', 'northwest');

nexttile;
plot(x(window), phiJanssen(window), 'Color', [0.04 0.38 0.68], ...
    'LineWidth', 1.65); hold on;
plot(x(window), phiMF12(window), '--', 'Color', [0.78 0.18 0.46], ...
    'LineWidth', 1.15);
plot(x(window), phiStokes31(window), 'Color', [0.82 0.42 0.08], ...
    'LineWidth', 1.10);
grid on; xlim([-800, 800]); xlabel('x (m)'); ylabel('\phi_{S,3,diff} (m^2/s)');
title(sprintf('Surface potential; max |new MF12 - Janssen| = %.1e m^2/s', ...
    phiResidualMax));
legend({'Janssen regular R', 'new MF12 canonical t=0', ...
    'narrow-band Stokes \psi_{31}'}, 'Location', 'northwest');

sgtitle(sprintf(['Same deep-water unidirectional group at t=0: ', ...
    '22 primary modes, k_p=%.4f m^{-1}, A k_p=%.3f'], kp, Akp));

pngPath = fullfile(scriptDir, 'janssen_vs_new_mf12_canonical_t0_same_spectrum.png');
exportgraphics(fig, pngPath, 'Resolution', 180);
tablePath = fullfile(scriptDir, 'janssen_vs_new_mf12_canonical_t0_same_spectrum.csv');
waveforms = table(x(:), etaJanssen(:), etaMF12(:), etaStokes31(:), ...
    phiJanssen(:), phiMF12(:), phiStokes31(:), ...
    'VariableNames', {'x_m', 'eta_janssen_R_m', 'eta_new_mf12_R_m', ...
    'eta_stokes31_m', 'phi_janssen_R_m2ps', 'phi_new_mf12_R_m2ps', ...
    'phi_stokes31_m2ps'});
writetable(waveforms, tablePath);

fprintf('Janssen versus new MF12 canonical-t0, same spectrum\n');
fprintf('  modes=%d; max residual {eta,phi}={%.3e, %.3e}\n', ...
    numel(a), etaResidualMax, phiResidualMax);
fprintf('  max Stokes {eta,phi}={%.10g, %.10g}\n', ...
    max(abs(etaStokes31)), max(abs(phiStokes31)));
fprintf('  PNG: %s\n  CSV: %s\n', pngPath, tablePath);
