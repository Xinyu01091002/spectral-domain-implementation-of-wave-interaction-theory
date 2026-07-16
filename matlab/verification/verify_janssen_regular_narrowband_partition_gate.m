% Verify the narrow-band limits of the finite non-diagonal Janssen R sector.
%
% This is deliberately a small calculation: four primary discretizations
% (at most five modes) and a two-tone coalescence scan.  It establishes two
% separate facts which must not be conflated:
%   1. each off-diagonal R kernel is finite as the four-wave detuning closes;
%   2. the sum of *only* non-diagonal R terms does not have a universal
%      discrete narrow-band Stokes limit.  Its limit changes when the same
%      carrier amplitude is partitioned among coincident primary modes.
%
% The latter is expected: exact carrier-diagonal cubic terms are excluded
% from the non-diagonal catalogue and must be supplied by the carrier-band
% normal-form/MF12 diagonal sector before comparison with a complete Stokes
% third-order fundamental is meaningful.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 1;
kp = 1;
omegaP = sqrt(g * kp);
A = 0.04;
xQuadrature = pi / (2 * kp);
sigma = logspace(-1, -4, 13).';

% All cases have the same focused carrier amplitude sum(a)=A.  The last
% two cases have identical locations but different amplitude partitions.
cases = {
    struct('name', 'two equal modes', 'offsets', [-1/2, 1/2], ...
        'weights', [1, 1]), ...
    struct('name', 'three binomial modes', 'offsets', [-1, 0, 1], ...
        'weights', [1, 2, 1]), ...
    struct('name', 'five binomial modes', 'offsets', [-2, -1, 0, 1, 2], ...
        'weights', [1, 4, 6, 4, 1]), ...
    struct('name', 'five equal modes', 'offsets', [-2, -1, 0, 1, 2], ...
        'weights', ones(1, 5)) ...
    };

etaStokes = -kp^2 * A^3 / 8;
phiStokes = -3 * kp * omegaP * A^3 / 8;
nCase = numel(cases);
etaRatio = zeros(numel(sigma), nCase);
phiRatio = zeros(numel(sigma), nCase);

for caseIndex = 1:nCase
    weights = cases{caseIndex}.weights;
    a = A .* weights ./ sum(weights);
    for sigmaIndex = 1:numel(sigma)
        kx = kp + sigma(sigmaIndex) .* cases{caseIndex}.offsets;
        coeffs = struct('g', g, 'a', a, 'b', zeros(size(a)), ...
            'kx', kx, 'ky', zeros(size(kx)));
        [~, ~, ~, catalogue] = ...
            janssen_deepwater_regular_subharmonic_spectral_1d( ...
            coeffs, 20 * pi, 256, 0);

        etaCrest = real(sum(catalogue.etaCoefficient));
        phiQuadrature = real(sum(catalogue.phiCoefficient .* ...
            exp(1i .* catalogue.kx .* xQuadrature)));
        etaRatio(sigmaIndex, caseIndex) = etaCrest / etaStokes;
        phiRatio(sigmaIndex, caseIndex) = phiQuadrature / phiStokes;
    end
end

% A single repeated kernel approaches the Stokes first-harmonic pair from
% both sides, while the phase-locked stationary coordinate diverges.
epsilonPositive = logspace(-1, -5, 13).';
epsilon = [-flipud(epsilonPositive); epsilonPositive];
nEpsilon = numel(epsilon);
detuning = zeros(nEpsilon, 1);
etaKernel = zeros(nEpsilon, 1);
phiKernel = zeros(nEpsilon, 1);
phaseLockedCoordinate = zeros(nEpsilon, 1);
for epsilonIndex = 1:nEpsilon
    kSecondary = kp + epsilon(epsilonIndex);
    r = janssen_deepwater_repeated_r_1d(kp, kSecondary, g);
    tKernel = janssen_deepwater_t_1d( ...
        r.target, kSecondary, kp, kp, g);
    detuning(epsilonIndex) = tKernel.detuning;
    etaKernel(epsilonIndex) = r.eta;
    phiKernel(epsilonIndex) = r.phiS;
    phaseLockedCoordinate(epsilonIndex) = -tKernel.value / tKernel.detuning;
end

assert(all(isfinite([etaRatio(:); phiRatio(:); etaKernel; phiKernel; ...
    phaseLockedCoordinate])), 'narrowband_gate:nonFinite', ...
    'The regular-coordinate narrow-band gate produced a non-finite value.');
assert(abs(etaKernel(1) + 1/8) < 4e-6 && ...
    abs(etaKernel(end) + 1/8) < 4e-6 && ...
    abs(phiKernel(1) + 3/8) < 4e-6 && ...
    abs(phiKernel(end) + 3/8) < 4e-6, ...
    'narrowband_gate:kernelLimit', ...
    'The repeated Janssen kernel did not recover its two-sided finite limit.');
assert(max(etaRatio(end, :)) - min(etaRatio(end, :)) > 0.2 && ...
    max(phiRatio(end, :)) - min(phiRatio(end, :)) > 0.2, ...
    'narrowband_gate:partitionDependence', ...
    'The non-diagonal sum unexpectedly lost its partition dependence.');

partitionRows = table(strings(nCase, 1), zeros(nCase, 1), ...
    zeros(nCase, 1), zeros(nCase, 1), 'VariableNames', ...
    {'partition', 'primary_mode_count', 'eta_ratio_at_sigma_min', ...
    'phi_ratio_at_sigma_min'});
for caseIndex = 1:nCase
    partitionRows.partition(caseIndex) = string(cases{caseIndex}.name);
    partitionRows.primary_mode_count(caseIndex) = ...
        numel(cases{caseIndex}.weights);
    partitionRows.eta_ratio_at_sigma_min(caseIndex) = ...
        etaRatio(end, caseIndex);
    partitionRows.phi_ratio_at_sigma_min(caseIndex) = ...
        phiRatio(end, caseIndex);
end
kernelRows = table(epsilon, detuning, etaKernel, phiKernel, ...
    phaseLockedCoordinate);

writetable(partitionRows, fullfile(scriptDir, ...
    'janssen_regular_narrowband_partition_limits.csv'));
writetable(kernelRows, fullfile(scriptDir, ...
    'janssen_regular_two_sided_coalescence.csv'));

colours = [0.08, 0.35, 0.56; 0.18, 0.55, 0.25; ...
    0.78, 0.39, 0.08; 0.57, 0.25, 0.62];
fig = figure('Color', 'w', 'Position', [80, 80, 1200, 780]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
hold on;
for caseIndex = 1:nCase
    semilogx(sigma, etaRatio(:, caseIndex), 'o-', 'Color', ...
        colours(caseIndex, :), 'LineWidth', 1.2, 'MarkerSize', 4);
end
yline(1, 'k--', 'Stokes total');
grid on; set(gca, 'XDir', 'reverse');
xlabel('\sigma/k_p'); ylabel('non-diagonal R / Stokes \eta_{31}');
title('Elevation: no universal discrete narrow-band limit');
legend([cellfun(@(s) s.name, cases, 'UniformOutput', false), ...
    {'complete Stokes'}], 'Location', 'eastoutside');

nexttile;
hold on;
for caseIndex = 1:nCase
    semilogx(sigma, phiRatio(:, caseIndex), 's-', 'Color', ...
        colours(caseIndex, :), 'LineWidth', 1.2, 'MarkerSize', 4);
end
yline(1, 'k--', 'Stokes total');
grid on; set(gca, 'XDir', 'reverse');
xlabel('\sigma/k_p'); ylabel('non-diagonal R / Stokes \phi_{31}');
title('Surface potential: the same missing diagonal sector');

nexttile;
loglog(abs(epsilon), abs(etaKernel + 1/8), 'o', ...
    'Color', [0.04, 0.38, 0.56], 'MarkerSize', 4); hold on;
loglog(abs(epsilon), abs(phiKernel + 3/8), 's', ...
    'Color', [0.18, 0.55, 0.24], 'MarkerSize', 4);
reference = abs(epsilon).^1 .* abs(etaKernel(1) + 1/8) / abs(epsilon(1));
loglog(abs(epsilon), reference, 'k--', 'LineWidth', 1.0);
grid on;
xlabel('|\epsilon|/k_p'); ylabel('kernel-limit error');
title('One repeated R kernel is finite from both sides');
legend({'|R_\eta+1/8|', '|R_{\phi_S}+3/8|', 'O(|\epsilon|)'}, ...
    'Location', 'northwest');

nexttile;
loglog(abs(epsilon), abs(phaseLockedCoordinate), 'o-', ...
    'Color', [0.72, 0.18, 0.12], 'LineWidth', 1.2, 'MarkerSize', 4); hold on;
reference = abs(phaseLockedCoordinate(1)) .* ...
    (abs(epsilon) ./ abs(epsilon(1))).^(-2);
loglog(abs(epsilon), reference, 'k--', 'LineWidth', 1.0);
grid on;
xlabel('|\epsilon|/k_p'); ylabel('|-T/\delta|');
title('Only the stationary phase-locked coordinate diverges');
legend({'computed', 'O(|\epsilon|^{-2})'}, 'Location', 'northwest');

sgtitle(['Deep-water unidirectional Janssen regular-coordinate narrow-band gate ', ...
    '(g=k_p=1, A=0.04; at most five primary modes)']);
pngPath = fullfile(scriptDir, ...
    'janssen_regular_narrowband_partition_gate.png');
exportgraphics(fig, pngPath, 'Resolution', 180);

fprintf('PASS: Janssen narrow-band partition gate\n');
fprintf('  two-sided kernel limit {Reta,Rphi} = {%.10g, %.10g} and {%.10g, %.10g}\n', ...
    etaKernel(1), phiKernel(1), etaKernel(end), phiKernel(end));
for caseIndex = 1:nCase
    fprintf('  %-22s ratios {eta,phi} at sigma=%g: {%.10g, %.10g}\n', ...
        cases{caseIndex}.name, sigma(end), etaRatio(end, caseIndex), ...
        phiRatio(end, caseIndex));
end
fprintf('  PNG: %s\n', pngPath);
