% Deep-water narrow-band wave-group test of complete MF12 third subharmonics.
% The bandwidth parameter eps contracts all component offsets toward k0=1.
% Pole removal fixes only the divergent mismatch principal part; finite target
% free-mode content remains intentionally unspecified.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 1;
h = 30;
order = 3;
Ux = 0;
Uy = 0;
% Single-direction reduction of the repository Gaussian wave-group spectrum.
% The source case has kp=0.0279 and kw_left=kw_right=0.004606; set k0=1
% while preserving its relative bandwidth and its left/right parameterization.
kp_source = 0.0279;
kw_left_source = 0.004606;
kw_right_source = 0.004606;
relativeWidthLeft = kw_left_source / kp_source;
relativeWidthRight = kw_right_source / kp_source;
offsetLabels = -2:2;
offsets = offsetLabels * relativeWidthRight;
offsets(offsetLabels < 0) = offsetLabels(offsetLabels < 0) * relativeWidthLeft;
a = 0.04 * exp(-0.5 * (offsets ./ ...
    [relativeWidthLeft, relativeWidthLeft, relativeWidthRight, relativeWidthRight, relativeWidthRight]).^2);
b = zeros(size(a));
x = linspace(-200, 200, 1601);
epsValues = [1/40, 1/50, 1/60, 1/80, 1/100, 1/120, 1/160, 1/200];

etaRaw = zeros(numel(epsValues), numel(x));
phiRaw = zeros(numel(epsValues), numel(x));
for q = 1:numel(epsValues)
    kx = 1 + offsets * epsValues(q);
    coeffs = mf12_direct_coefficients(order, g, h, a, b, kx, zeros(size(kx)), Ux, Uy);
    [etaRaw(q,:), phiRaw(q,:)] = mf12_complete_third_subharmonic_surface(coeffs, x);
end

% One-sided Laurent fit of the complete reconstructed subharmonic surface.
% The scaled field is p_-2+p_-1 eps+O(eps^2). Retaining only this order
% avoids ill-conditioned high-degree fits in double precision.
design = [ones(numel(epsValues), 1), epsValues(:), epsValues(:).^2];
etaScaledFit = design \ (epsValues(:).^2 .* etaRaw);
phiScaledFit = design \ (epsValues(:).^2 .* phiRaw);
etaRegular = zeros(size(etaRaw));
phiRegular = zeros(size(phiRaw));
for q = 1:numel(epsValues)
    e = epsValues(q);
    etaRegular(q,:) = etaRaw(q,:) - etaScaledFit(1,:)/e^2 - etaScaledFit(2,:)/e;
    phiRegular(q,:) = phiRaw(q,:) - phiScaledFit(1,:)/e^2 - phiScaledFit(2,:)/e;
end

rawMax = max(abs(etaRaw), [], 2);
regularMax = max(abs(etaRegular), [], 2);
snapshot = numel(epsValues); % Show the strongest near-resonant contrast.
ks = 1 + offsets * epsValues(snapshot);
etaLinear = sum(a(:) .* cos(-ks(:) * x), 1);
kp = 1;
lambda_p = 2*pi/kp;
xNorm = x/lambda_p;
akp = sum(a)*kp;

fprintf('Wave-group complete MF12 third-subharmonic pole removal, eps -> 0+\n');
fprintf('  components: %d, offsets: [%s]\n', numel(offsets), num2str(offsets));
fprintf('  focused A*k_p: %.8g\n', akp);
fprintf('  raw max |eta_3sub| at eps=%g: %.8g\n', epsValues(end), rawMax(end));
fprintf('  regularized max |eta_3sub| at eps=%g: %.8g\n', epsValues(end), regularMax(end));
fprintf('  FLAG: finite target-free-mode convention remains unspecified.\n');

fig = figure('Color', 'w', 'Position', [100, 100, 1120, 720]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot(xNorm, etaRaw(snapshot,:)/lambda_p, 'Color', [0.75 0.16 0.12], 'LineWidth', 1.1); hold on;
plot(xNorm, etaRegular(snapshot,:)/lambda_p, 'Color', [0.04 0.38 0.56], 'LineWidth', 1.3);
grid on; xlim([min(xNorm), max(xNorm)]);
xlabel('x/\lambda_p'); ylabel('\eta_{3,sub}/\lambda_p');
legend({'raw MF12', 'Laurent-subtracted'}, 'Location', 'northwest');
title(['Same physical scale, \epsilon=' num2str(epsValues(snapshot)) ...
    ', A k_p=' num2str(akp, '%.3f')]);

nexttile;
plot(xNorm, etaRegular(snapshot,:)/lambda_p, 'Color', [0.04 0.38 0.56], 'LineWidth', 1.3);
grid on; xlim([min(xNorm), max(xNorm)]);
xlabel('x/\lambda_p'); ylabel('\eta_{3,sub}^{finite}/\lambda_p');
title('Finite part zoomed: its structure is retained');

nexttile;
plot(xNorm, etaLinear/lambda_p, 'Color', [0.18 0.18 0.18], 'LineWidth', 1.1);
grid on; xlim([min(xNorm), max(xNorm)]);
xlabel('x/\lambda_p'); ylabel('\eta_1/\lambda_p');
title('Input five-component Gaussian group');

nexttile;
loglog(epsValues, rawMax, 'o-', 'Color', [0.75 0.16 0.12], 'LineWidth', 1.4, ...
    'MarkerFaceColor', [0.75 0.16 0.12]); hold on;
loglog(epsValues, regularMax, 's-', 'Color', [0.04 0.38 0.56], 'LineWidth', 1.4, ...
    'MarkerFaceColor', [0.04 0.38 0.56]);
grid on; set(gca, 'XDir', 'reverse');
xlabel('bandwidth parameter \epsilon'); ylabel('max_x |\eta_{3,sub}|/\lambda_p');
legend({'raw MF12', 'Laurent-subtracted'}, 'Location', 'northwest');
title('Wave-group near-coalescence behavior');

outDir = fullfile(scriptDir, 'output');
if ~exist(outDir, 'dir'), mkdir(outDir); end
outFile = fullfile(outDir, 'wavegroup_complete_third_subharmonic_pole_removal.png');
exportgraphics(fig, outFile, 'Resolution', 180);
save(fullfile(outDir, 'wavegroup_complete_third_subharmonic_pole_removal.mat'), ...
    'offsets', 'a', 'b', 'epsValues', 'x', 'etaRaw', 'phiRaw', ...
    'etaRegular', 'phiRegular', 'etaScaledFit', 'phiScaledFit');
fprintf('Wrote %s\n', outFile);
