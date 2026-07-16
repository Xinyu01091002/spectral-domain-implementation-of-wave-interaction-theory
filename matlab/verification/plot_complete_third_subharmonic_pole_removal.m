% Compare the complete MF12 third-order subharmonic surface before and after
% removal of its one-sided deep-water Laurent mismatch principal part.
%
% Scope: unidirectional three-tone packet, t=0, h=30 (deep-water proxy),
% k_j=1+s_j eps with s={0,1,2}, eps -> 0+. Every third-order difference
% branch retained by MF12 is included: n-2m, 2n-m, and n +/- m +/- p with
% at least one minus sign. The finite target-free-mode convention is NOT
% fixed by this procedure.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 1;
h = 30;
order = 3;
Ux = 0;
Uy = 0;
slopes = [0, 1, 2];
a = [0.08, 0.06, 0.04];
b = [0, 0, 0];
x = linspace(0, 2*pi, 601);
epsValues = [1/40, 1/50, 1/60, 1/80, 1/100, 1/120, 1/160, 1/200];

etaRaw = zeros(numel(epsValues), numel(x));
phiRaw = zeros(numel(epsValues), numel(x));
for q = 1:numel(epsValues)
    epsNow = epsValues(q);
    kx = 1 + slopes * epsNow;
    coeffs = mf12_direct_coefficients(order, g, h, a, b, kx, zeros(size(kx)), Ux, Uy);
    [etaRaw(q,:), phiRaw(q,:)] = mf12_complete_third_subharmonic_surface(coeffs, x);
end

% Fit Y(eps)=p_-2/eps^2+p_-1/eps+p_0+... independently at every x.
design = [ones(numel(epsValues), 1), epsValues(:), epsValues(:).^2, ...
    epsValues(:).^3, epsValues(:).^4];
etaScaledFit = design \ ((epsValues(:).^2 .* etaRaw) );
phiScaledFit = design \ ((epsValues(:).^2 .* phiRaw) );
etaPole2 = etaScaledFit(1,:);
etaPole1 = etaScaledFit(2,:);
phiPole2 = phiScaledFit(1,:);
phiPole1 = phiScaledFit(2,:);

etaRegular = zeros(size(etaRaw));
phiRegular = zeros(size(phiRaw));
for q = 1:numel(epsValues)
    epsNow = epsValues(q);
    etaRegular(q,:) = etaRaw(q,:) - etaPole2/epsNow^2 - etaPole1/epsNow;
    phiRegular(q,:) = phiRaw(q,:) - phiPole2/epsNow^2 - phiPole1/epsNow;
end

rawMax = max(abs(etaRaw), [], 2);
regularMax = max(abs(etaRegular), [], 2);
fprintf('Complete MF12 third-subharmonic pole removal, eps -> 0+\n');
fprintf('  raw max |eta_3sub| at eps=%g: %.8g\n', epsValues(end), rawMax(end));
fprintf('  regularized max |eta_3sub| at eps=%g: %.8g\n', epsValues(end), regularMax(end));
fprintf('  FLAG: finite target-free-mode convention remains unspecified.\n');

fig = figure('Color', 'w', 'Position', [100, 100, 1100, 720]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot(x, etaRaw(end,:), 'Color', [0.75 0.16 0.12], 'LineWidth', 1.4);
grid on; xlim([x(1), x(end)]);
xlabel('x'); ylabel('\eta_{3,sub}');
title(sprintf('Raw MF12, complete third subharmonic (\\epsilon=%g)', epsValues(end)));

nexttile;
plot(x, etaRegular(end,:), 'Color', [0.04 0.38 0.56], 'LineWidth', 1.4);
grid on; xlim([x(1), x(end)]);
xlabel('x'); ylabel('\eta_{3,sub}^{finite}');
title('After one-sided Laurent mismatch removal');

nexttile;
loglog(epsValues, rawMax, 'o-', 'Color', [0.75 0.16 0.12], 'LineWidth', 1.4, ...
    'MarkerFaceColor', [0.75 0.16 0.12]); hold on;
loglog(epsValues, regularMax, 's-', 'Color', [0.04 0.38 0.56], 'LineWidth', 1.4, ...
    'MarkerFaceColor', [0.04 0.38 0.56]);
grid on; set(gca, 'XDir', 'reverse');
xlabel('\\epsilon'); ylabel('max_x |\\eta_{3,sub}|');
legend({'raw MF12', 'Laurent-subtracted'}, 'Location', 'northwest');
title('Near-coalescence behavior');

nexttile;
yyaxis left
plot(x, phiRaw(end,:), 'Color', [0.75 0.16 0.12], 'LineWidth', 1.1);
ylabel('raw \phi_{3,sub}');
yyaxis right
plot(x, phiRegular(end,:), 'Color', [0.04 0.38 0.56], 'LineWidth', 1.4);
ylabel('finite \phi_{3,sub}');
ax = gca;
ax.YAxis(1).Color = [0.75 0.16 0.12];
ax.YAxis(2).Color = [0.04 0.38 0.56];
grid on; xlim([x(1), x(end)]);
xlabel('x');
title('Surface potential: raw and finite parts on their own scales');

outDir = fullfile(scriptDir, 'output');
if ~exist(outDir, 'dir'), mkdir(outDir); end
outFile = fullfile(outDir, 'complete_third_subharmonic_pole_removal.png');
exportgraphics(fig, outFile, 'Resolution', 180);
save(fullfile(outDir, 'complete_third_subharmonic_pole_removal.mat'), ...
    'slopes', 'a', 'b', 'epsValues', 'x', 'etaRaw', 'phiRaw', ...
    'etaRegular', 'phiRegular', 'etaPole2', 'etaPole1', 'phiPole2', 'phiPole1');
fprintf('Wrote %s\n', outFile);
