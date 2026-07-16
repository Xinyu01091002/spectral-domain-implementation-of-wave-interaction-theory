% Verify the MF12 carrier-diagonal Stokes limit and the mapped canonical_t0
% coalescence behavior.  Both checks are deliberately tiny.
%
% Gate A: MF12's own diagonal single-carrier map is compared with the
% deep-water Laitone/MF12 Stokes representation.  The input amplitude is
% the MF12 physical first-harmonic label, so eta has no cubic first harmonic.
%
% Gate B: mapped MF12 eta_base plus Janssen R_non-diag is narrowed through
% several discrete carrier partitions.  It verifies the deterministic
% primary-coordinate completion against the coalesced canonical limit.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

%% Gate A: exact MF12 carrier-diagonal Stokes representation.
gA = 9.81;
kA = 1.3;
hA = 30;
omegaA = sqrt(gA * kA);
xA = linspace(0, 2 * pi / kA, 1001);
amplitudesA = [0.04, 0.02, 0.01, 0.005].';
etaResidual = zeros(size(amplitudesA));
phiResidual = zeros(size(amplitudesA));

for amplitudeIndex = 1:numel(amplitudesA)
    aA = amplitudesA(amplitudeIndex);
    % The legacy coefficient builder requires more than one primary mode.
    % Three negligible, non-commensurate companions leave the target
    % single-wave coefficients unchanged to the displayed precision.
    coeffsA = mf12_direct_coefficients(3, gA, hA, ...
        [aA, 1e-14, 1e-14, 1e-14], zeros(1, 4), ...
        [kA, 0.9, 1.8, 2.4], zeros(1, 4), 0, 0);
    [etaMF12, phiMF12] = mf12_direct_surface( ...
        3, coeffsA, xA, zeros(size(xA)), 0);

    theta = -kA .* xA;
    etaStokes = aA .* cos(theta) ...
        + 0.5 .* kA .* aA^2 .* cos(2 .* theta) ...
        + 3/8 .* kA^2 .* aA^3 .* cos(3 .* theta);
    % MF12's phiS convention has the opposite sign to the positive bulk-
    % potential convention used in the reader-facing Stokes notes.
    C = -1/8;
    phiStokes = -omegaA .* aA ./ kA .* (sin(theta) ...
        + kA .* aA .* cos(theta) .* sin(theta) ...
        + kA^2 .* aA^2 .* (C + 1/4 + 3/4 .* cos(2 .* theta)) ...
        .* sin(theta));
    etaResidual(amplitudeIndex) = max(abs(etaMF12 - etaStokes));
    phiResidual(amplitudeIndex) = max(abs(phiMF12 - phiStokes));
end

assert(max(etaResidual) < 1e-10 && max(phiResidual) < 1e-10, ...
    'mf12_diagonal_gate:singleWaveMismatch', ...
    'MF12 carrier-diagonal fields do not match the MF12/Stokes limit.');

%% Gate B: mapped MF12-base plus Janssen-R composite at coalescence.
gB = 1;
hB = 30;
kp = 1;
A = 0.04;
m = 100;
Lx = 2 * pi * m;
Nx = 1024;
Ly = 2 * pi;
Ny = 1;
q = [1; 1/2; 1/4];
cubicMatrix = [q, q.^2, q.^3];
kGrid = (2 * pi / Lx) .* [0:Nx/2, -Nx/2+1:-1].';
carrierMask = abs(abs(kGrid) - kp) < 0.5;
xQuadrature = pi / (2 * kp);

cases = {
    struct('name', "two equal", 'offsets', [-1, 1], 'weights', [1, 1]), ...
    struct('name', "three binomial", 'offsets', [-1, 0, 1], ...
        'weights', [1, 2, 1]), ...
    struct('name', "five binomial", 'offsets', [-2, -1, 0, 1, 2], ...
        'weights', [1, 4, 6, 4, 1]), ...
    struct('name', "five equal", 'offsets', [-2, -1, 0, 1, 2], ...
        'weights', ones(1, 5)) ...
    };
nCase = numel(cases);
etaBaseCubic = zeros(nCase, 1);
etaRCubic = zeros(nCase, 1);
etaFullCubic = zeros(nCase, 1);
phiBaseCubic = zeros(nCase, 1);
phiRCubic = zeros(nCase, 1);
phiFullCubic = zeros(nCase, 1);

for caseIndex = 1:nCase
    etaBaseAtScale = zeros(3, 1);
    etaRAtScale = zeros(3, 1);
    etaFullAtScale = zeros(3, 1);
    phiBaseAtScale = zeros(3, 1);
    phiRAtScale = zeros(3, 1);
    phiFullAtScale = zeros(3, 1);
    kx = kp + cases{caseIndex}.offsets ./ m;
    for scaleIndex = 1:numel(q)
        a = q(scaleIndex) .* A .* cases{caseIndex}.weights ./ ...
            sum(cases{caseIndex}.weights);
        coeffs = mf12_direct_coefficients(3, gB, hB, a, zeros(size(a)), ...
            kx, zeros(size(kx)), 0, 0);
        [aMF12, bMF12] = janssen_deepwater_primary_coordinate_map_1d( ...
            coeffs.a, coeffs.b, coeffs.kx);
        coeffsBase = mf12_direct_coefficients(3, coeffs.g, coeffs.h, ...
            aMF12, bMF12, coeffs.kx, coeffs.ky, coeffs.Ux, coeffs.Uy);
        coeffsBase.third_order_subharmonic_mode = 'skip';
        [etaBase, phiBase] = mf12_spectral_surface( ...
            coeffsBase, Lx, Ly, Nx, Ny, 0);
        [etaR, phiR] = janssen_deepwater_regular_subharmonic_spectral_1d( ...
            coeffs, Lx, Nx, 0);
        [etaFull, phiFull] = mf12_canonical_t0_surface_deepwater_1d( ...
            coeffs, Lx, Ly, Nx, Ny);
        assert(max(abs(etaFull(:) - etaBase(:) - etaR(:))) < 2e-12 && ...
            max(abs(phiFull(:) - phiBase(:) - phiR(:))) < 2e-12, ...
            'mf12_diagonal_gate:compositionMismatch', ...
            'canonical_t0 is not exactly mapped-MF12-base plus R.');

        etaBaseAtScale(scaleIndex) = carrier_projection(etaBase, 0, ...
            kGrid, carrierMask, Nx);
        etaRAtScale(scaleIndex) = carrier_projection(etaR, 0, ...
            kGrid, carrierMask, Nx);
        etaFullAtScale(scaleIndex) = carrier_projection(etaFull, 0, ...
            kGrid, carrierMask, Nx);
        phiBaseAtScale(scaleIndex) = carrier_projection(phiBase, ...
            xQuadrature, kGrid, carrierMask, Nx);
        phiRAtScale(scaleIndex) = carrier_projection(phiR, ...
            xQuadrature, kGrid, carrierMask, Nx);
        phiFullAtScale(scaleIndex) = carrier_projection(phiFull, ...
            xQuadrature, kGrid, carrierMask, Nx);
    end
    etaBaseFit = cubicMatrix \ etaBaseAtScale;
    etaRFit = cubicMatrix \ etaRAtScale;
    etaFullFit = cubicMatrix \ etaFullAtScale;
    phiBaseFit = cubicMatrix \ phiBaseAtScale;
    phiRFit = cubicMatrix \ phiRAtScale;
    phiFullFit = cubicMatrix \ phiFullAtScale;
    etaBaseCubic(caseIndex) = etaBaseFit(3);
    etaRCubic(caseIndex) = etaRFit(3);
    etaFullCubic(caseIndex) = etaFullFit(3);
    phiBaseCubic(caseIndex) = phiBaseFit(3);
    phiRCubic(caseIndex) = phiRFit(3);
    phiFullCubic(caseIndex) = phiFullFit(3);
end

etaCanonicalStokes = -A^3 / 8;
phiCanonicalStokes = -3 * A^3 / 8;
etaFullRatio = etaFullCubic ./ etaCanonicalStokes;
phiFullRatio = phiFullCubic ./ phiCanonicalStokes;
assert(max(abs(etaFullRatio - 1)) < 1e-3 && ...
    max(abs(phiFullRatio - 1)) < 1e-3, ...
    'mf12_diagonal_gate:partitionDependence', ...
    'The mapped canonical composite did not recover the coalesced Stokes limit.');

results = table(string(cellfun(@(s) s.name, cases, 'UniformOutput', false)).', ...
    etaBaseCubic, etaRCubic, etaFullCubic, etaFullRatio, ...
    phiBaseCubic, phiRCubic, phiFullCubic, phiFullRatio, ...
    'VariableNames', {'partition', 'eta_base_cubic', 'eta_R_cubic', ...
    'eta_full_cubic', 'eta_full_over_canonical_stokes', 'phi_base_cubic', ...
    'phi_R_cubic', 'phi_full_cubic', 'phi_full_over_canonical_stokes'});
writetable(results, fullfile(scriptDir, ...
    'mf12_diagonal_and_composite_coalescence.csv'));

fig = figure('Color', 'w', 'Position', [90, 90, 1200, 520]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
loglog(amplitudesA, etaResidual, 'o-', 'Color', [0.04, 0.38, 0.56], ...
    'LineWidth', 1.25, 'MarkerSize', 5); hold on;
loglog(amplitudesA, phiResidual, 's-', 'Color', [0.18, 0.55, 0.24], ...
    'LineWidth', 1.25, 'MarkerSize', 5);
grid on;
xlabel('MF12 first-harmonic amplitude a');
ylabel('max Stokes residual');
title('Gate A: MF12 carrier diagonal equals its Stokes limit');
legend({'\eta', '\phi_S'}, 'Location', 'northwest');

nexttile;
bar([etaFullRatio, phiFullRatio], 'grouped');
yline(1, 'k--', 'canonical Stokes reference');
grid on;
xticklabels(cellstr(string(cellfun(@(s) s.name, cases, 'UniformOutput', false))));
xtickangle(20);
ylabel('mapped composite / canonical Stokes reference');
title('Gate B: mapped MF12 base + R recovers coalesced limit');
legend({'\eta cubic carrier band', '\phi_S cubic carrier band'}, ...
    'Location', 'northwest');

sgtitle('MF12 diagonal validation and mapped canonical_t0 coalescence');
pngPath = fullfile(scriptDir, ...
    'mf12_diagonal_and_composite_coalescence.png');
exportgraphics(fig, pngPath, 'Resolution', 180);

fprintf('PASS: MF12 diagonal and composite coalescence gate\n');
fprintf('  single-wave max residuals {eta,phiS} = {%.3e, %.3e}\n', ...
    max(etaResidual), max(phiResidual));
for caseIndex = 1:nCase
    fprintf('  %-16s full ratios {eta,phiS} = {%.8g, %.8g}\n', ...
        cases{caseIndex}.name, etaFullRatio(caseIndex), ...
        phiFullRatio(caseIndex));
end
fprintf('  PNG: %s\n', pngPath);

function value = carrier_projection(field, x0, kGrid, mask, Nx)
spectrum = fft(field(:)) ./ Nx;
value = real(sum(spectrum .* mask .* exp(1i .* kGrid .* x0)));
end
