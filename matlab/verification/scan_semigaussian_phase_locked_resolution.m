% Fixed physical semi-Gaussian spectrum: test whether phase-locked third subharmonics worsen as dk decreases.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 9.81;
kp = 0.0279;
h = 10 / kp;
kwLeft = 0.004606;
alpha = 8;
kwRight = sqrt(kp^2 / (2 * log(10^alpha)));
Akp = 0.12;
Afocus = Akp / kp;
Ux = 0;
Uy = 0;
t = 0;
domainLengths = [2000, 3000, 4000, 5000];
Nx = 512;
Ny = 1;
Ly = 100;

rows = zeros(numel(domainLengths), 5);
for q = 1:numel(domainLengths)
    Lx = domainLengths(q);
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
    b = zeros(size(a));

    coeffs = mf12_direct_coefficients(3, g, h, a, b, kx, ky, Ux, Uy);
    coeffs.third_order_subharmonic_mode = 'include';
    etaInclude = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);
    coeffs.third_order_subharmonic_mode = 'skip';
    etaSkip = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);
    etaSub = etaInclude(1,1) - etaSkip(1,1);

    rows(q,:) = [dk, numel(kx), sum(a), etaSub, etaInclude(1,1)];
    fprintf('Lx=%g m, dk=%.8g, N=%d, eta3subPL(0)=%.8g m\n', ...
        Lx, dk, numel(kx), etaSub);
end

results = array2table(rows, 'VariableNames', ...
    {'dk', 'component_count', 'focused_linear_crest', 'eta3sub_phase_locked', 'eta_total_phase_locked'});
csvPath = fullfile(scriptDir, 'semigaussian_phase_locked_resolution_scan.csv');
writetable(results, csvPath);

fig = figure('Color', 'w', 'Position', [100, 100, 900, 420]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
loglog(rows(:,1), abs(rows(:,4)), 'o-', 'Color', [0.75 0.16 0.12], ...
    'MarkerFaceColor', [0.75 0.16 0.12], 'LineWidth', 1.4);
set(gca, 'XDir', 'reverse'); grid on;
xlabel('\Delta k (m^{-1})'); ylabel('|\eta_{3,sub}^{PL}(0)| (m)');
title('Phase-locked third subharmonic at fixed physical spectrum');

nexttile;
plot(rows(:,1), rows(:,2), 'o-', 'Color', [0.10 0.35 0.65], ...
    'MarkerFaceColor', [0.10 0.35 0.65], 'LineWidth', 1.4);
set(gca, 'XDir', 'reverse'); grid on;
xlabel('\Delta k (m^{-1})'); ylabel('retained primary components');
title('Spectral resolution');

sgtitle(sprintf('Semi-Gaussian, k_p=%.4f m^{-1}, k_p h=10, k_w=%.4f m^{-1}, A k_p=%.2f', ...
    kp, kwLeft, Akp));
pngPath = fullfile(scriptDir, 'semigaussian_phase_locked_resolution_scan.png');
exportgraphics(fig, pngPath, 'Resolution', 180);

fprintf('Wrote %s\n', csvPath);
fprintf('Wrote %s\n', pngPath);
