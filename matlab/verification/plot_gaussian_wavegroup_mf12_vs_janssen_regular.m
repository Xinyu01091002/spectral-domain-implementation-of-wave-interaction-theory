% Physical semi-Gaussian comparison using the established wave-group setup.
% MF12 uses the phase-locked third-order difference sector; canonical_t0
% uses the independently derived regular R sector with b_K(0)=0.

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
Ux = 0;
Uy = 0;
Lx = 4000;
Ly = 100;
Nx = 2048;
Ny = 1;
t = 0;
dk = 2 * pi / Lx;

% Same FFT-grid-aligned semi-Gaussian primary spectrum and focus convention
% as the earlier physical wave-group plots.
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

coeffs = mf12_direct_coefficients(3, g, h, a, b, kx, ky, Ux, Uy);
coeffs.third_order_subharmonic_mode = 'include';
[etaPhaseLocked, phiPhaseLocked, X] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);

coeffs = mf12_set_target_free_modes(coeffs, []);
[etaCanonicalT0, phiCanonicalT0, XCanonical, ~, canonicalParts] = ...
    mf12_canonical_t0_surface_deepwater_1d(coeffs, Lx, Ly, Nx, Ny);
etaSkip = canonicalParts.eta_mf12_without_third_difference;
phiSkip = canonicalParts.phi_mf12_without_third_difference;
etaR = canonicalParts.eta_regular_third_difference;
phiR = canonicalParts.phi_regular_third_difference;
xR = XCanonical(1, :);
assert(max(abs(etaCanonicalT0 - etaSkip - etaR), [], 'all') < 1e-12 && ...
    max(abs(phiCanonicalT0 - phiSkip - phiR), [], 'all') < 1e-12, ...
    'canonical_t0 wrapper does not equal MF12(skip)+regular R.');

x = X(1, :);
x(x > Lx / 2) = x(x > Lx / 2) - Lx;
[x, ordering] = sort(x);
etaPhaseLocked = etaPhaseLocked(1, ordering);
phiPhaseLocked = phiPhaseLocked(1, ordering);
etaSkip = etaSkip(1, ordering);
phiSkip = phiSkip(1, ordering);
etaR = etaR(1, ordering);
phiR = phiR(1, ordering);
xRCentered = xR;
xRCentered(xRCentered > Lx / 2) = xRCentered(xRCentered > Lx / 2) - Lx;
assert(max(abs(x - xRCentered(ordering))) < 1e-10, 'Spectral grid mismatch.');

etaRegular = etaSkip + etaR;
phiRegular = phiSkip + phiR;
etaThirdMF12 = etaPhaseLocked - etaSkip;
phiThirdMF12 = phiPhaseLocked - phiSkip;
window = abs(x) <= 800;

fig = figure('Color', 'w', 'Position', [80, 80, 1260, 860]);
tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot(x(window), etaPhaseLocked(window), 'Color', [0.75 0.16 0.12], 'LineWidth', 1.0);
grid on; xlabel('x (m)'); ylabel('\eta (m)');
title(sprintf('Full MF12 with phase-locked subharmonics: max = %.3g m', ...
    max(abs(etaPhaseLocked))));

nexttile;
plot(x(window), etaRegular(window), 'Color', [0.04 0.38 0.56], 'LineWidth', 1.1); hold on;
plot(x(window), etaSkip(window), 'Color', [0.25 0.25 0.25], 'LineWidth', 0.85);
grid on; xlabel('x (m)'); ylabel('\eta (m)');
legend({'Canonical R + MF12 without phase-locked sector', 'MF12 phase-locked sector omitted'}, ...
    'Location', 'northwest');
title(sprintf('Finite regular reconstruction: max = %.3g m', max(abs(etaRegular))));

nexttile;
plot(x(window), phiPhaseLocked(window), 'Color', [0.75 0.16 0.12], 'LineWidth', 1.0);
grid on; xlabel('x (m)'); ylabel('\phi_S (m^2/s)');
title(sprintf('Full MF12 with phase-locked subharmonics: max = %.3g', ...
    max(abs(phiPhaseLocked))));

nexttile;
plot(x(window), phiRegular(window), 'Color', [0.04 0.38 0.56], 'LineWidth', 1.1); hold on;
plot(x(window), phiSkip(window), 'Color', [0.25 0.25 0.25], 'LineWidth', 0.85);
grid on; xlabel('x (m)'); ylabel('\phi_S (m^2/s)');
legend({'Canonical R + MF12 without phase-locked sector', 'MF12 phase-locked sector omitted'}, ...
    'Location', 'northwest');
title(sprintf('Finite regular reconstruction: max = %.3g', max(abs(phiRegular))));

nexttile;
plot(x(window), etaThirdMF12(window), 'Color', [0.75 0.16 0.12], 'LineWidth', 1.0); hold on;
plot(x(window), etaR(window), 'Color', [0.04 0.38 0.56], 'LineWidth', 1.1);
grid on; xlabel('x (m)'); ylabel('\eta_{3,sub} (m)');
legend({'MF12 phase-locked', 'Canonical R (b_K(0)=0)'}, 'Location', 'northwest');
title(sprintf('Third-order difference elevation: maxima {%.3g, %.3g}', ...
    max(abs(etaThirdMF12)), max(abs(etaR))));

nexttile;
plot(x(window), phiThirdMF12(window), 'Color', [0.75 0.16 0.12], 'LineWidth', 1.0); hold on;
plot(x(window), phiR(window), 'Color', [0.04 0.38 0.56], 'LineWidth', 1.1);
grid on; xlabel('x (m)'); ylabel('\phi_{S,3,sub} (m^2/s)');
legend({'MF12 phase-locked', 'Canonical R (b_K(0)=0)'}, 'Location', 'northwest');
title(sprintf('Third-order difference potential: maxima {%.3g, %.3g}', ...
    max(abs(phiThirdMF12)), max(abs(phiR))));

sgtitle(sprintf(['Physical deep-water semi-Gaussian group at t=0: ', ...
    'k_p=%.4f m^{-1}, k_p h=100, A k_p=%.3f'], kp, Akp));

pngPath = fullfile(scriptDir, 'semigaussian_mf12_vs_janssen_regular_waveforms.png');
exportgraphics(fig, pngPath, 'Resolution', 180);

results = table(max(abs(etaThirdMF12)), max(abs(etaR)), ...
    max(abs(phiThirdMF12)), max(abs(phiR)), ...
    'VariableNames', {'max_eta_phase_locked', 'max_eta_regular_R', ...
    'max_phi_phase_locked', 'max_phi_regular_R'});
csvPath = fullfile(scriptDir, 'semigaussian_mf12_vs_janssen_regular_waveforms.csv');
writetable(results, csvPath);

fprintf('Physical semi-Gaussian MF12 phase-locked versus canonical regular R\n');
fprintf('  components=%d, focused linear crest=%.10g m\n', numel(a), sum(a));
fprintf('  max |eta_3sub| {MF12,R} = {%.10g, %.10g} m\n', ...
    max(abs(etaThirdMF12)), max(abs(etaR)));
fprintf('  max |phi_3sub| {MF12,R} = {%.10g, %.10g} m^2/s\n', ...
    max(abs(phiThirdMF12)), max(abs(phiR)));
fprintf('  PNG: %s\n', pngPath);
fprintf('  CSV: %s\n', csvPath);
