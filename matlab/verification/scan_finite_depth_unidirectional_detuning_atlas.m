function summary = scan_finite_depth_unidirectional_detuning_atlas()
%SCAN_FINITE_DEPTH_UNIDIRECTIONAL_DETUNING_ATLAS Restricted small-divisor map.
%   Scans only peak-depth values k_p*d >= 0.6. The primary bands include
%   the controlled broad band used by the deep-water comparison. Generated
%   difference and cubic targets are retained even when |K|d < 0.6.

thisDirectory = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(thisDirectory);
addpath(genpath(matlabDirectory));

g = 9.81;
kp = 1;
depthValues = [0.6, 0.8, 1, 1.5, 2, 3, 5, 10, inf];
depthLabels = ["0.6", "0.8", "1", "1.5", "2", "3", "5", "10", ...
    "infinity"];
numberOfWavenumbers = 31;
bands = struct( ...
    'name', {"narrow", "controlled_broad", "stress_broad"}, ...
    'qMin', {0.8, 0.675611, 0.5}, ...
    'qMax', {1.2, 1.294922, 1.5});

numberOfCases = numel(depthValues) .* numel(bands);
bandName = strings(numberOfCases, 1);
kpDepth = zeros(numberOfCases, 1);
qMin = zeros(numberOfCases, 1);
qMax = zeros(numberOfCases, 1);
gridStep = zeros(numberOfCases, 1);
minimumPrimaryKd = zeros(numberOfCases, 1);
minimumTriadSumRelative = zeros(numberOfCases, 1);
minimumTriadDifferenceRelative = zeros(numberOfCases, 1);
minimumQuartetRawRelative = zeros(numberOfCases, 1);
minimumQuartetCoreRelative = zeros(numberOfCases, 1);
quartetCoreP01Relative = zeros(numberOfCases, 1);
minimumQuartetCoreRelativeBeta = zeros(numberOfCases, 1);
minimumQuartetCoreAbsTargetKd = zeros(numberOfCases, 1);
fractionQuartetCoreLowTargetKd = zeros(numberOfCases, 1);
fractionQuartetCoreNearDetuning = zeros(numberOfCases, 1);
numberZeroTargets = zeros(numberOfCases, 1);
numberCoreQuartets = zeros(numberOfCases, 1);
maximumCollisionResidual = zeros(numberOfCases, 1);
criticalTables = cell(numberOfCases, 1);

caseIndex = 0;
for bandIndex = 1:numel(bands)
    q = linspace(bands(bandIndex).qMin, bands(bandIndex).qMax, ...
        numberOfWavenumbers);
    k = kp .* q;
    dq = q(2) - q(1);
    for depthIndex = 1:numel(depthValues)
        caseIndex = caseIndex + 1;
        D = depthValues(depthIndex);
        h = D ./ kp;
        options = struct( ...
            'kp', kp, ...
            'nearCollisionRelativeWidth', 1.5 .* dq, ...
            'lowTargetKdThreshold', 0.6, ...
            'nearDetuningRelativeTolerance', 1e-3);
        diagnostics = ...
            finite_depth_unidirectional_detuning_diagnostics_1d( ...
            k, h, g, options);

        quartet = diagnostics.quartet;
        rawMask = ~quartet.exactCollision & ~quartet.zeroTarget;
        coreMask = quartet.nonDiagonalUsable;
        collisionScale = diagnostics.metadata.omegaP;
        collisionResidual = abs(quartet.nearestDelta4( ...
            quartet.exactCollision)) ./ collisionScale;

        rawRelative = quartet.relativeDetuning(rawMask);
        coreRelative = quartet.relativeDetuning(coreMask);
        coreBeta = quartet.relativeBeta(coreMask);
        coreTargetKd = quartet.absTargetKd(coreMask);
        coreLowTarget = quartet.lowTargetKd(coreMask);
        coreNearDetuning = quartet.nearDetuning(coreMask);

        bandName(caseIndex) = bands(bandIndex).name;
        kpDepth(caseIndex) = D;
        qMin(caseIndex) = q(1);
        qMax(caseIndex) = q(end);
        gridStep(caseIndex) = dq;
        minimumPrimaryKd(caseIndex) = q(1) .* D;
        minimumTriadSumRelative(caseIndex) = ...
            min(diagnostics.triadSum.relativeDetuning);
        minimumTriadDifferenceRelative(caseIndex) = ...
            min(diagnostics.triadDifference.relativeDetuning);
        minimumQuartetRawRelative(caseIndex) = min(rawRelative);
        minimumQuartetCoreRelative(caseIndex) = min(coreRelative);
        quartetCoreP01Relative(caseIndex) = percentile(coreRelative, 1);
        minimumQuartetCoreRelativeBeta(caseIndex) = min(coreBeta);
        minimumQuartetCoreAbsTargetKd(caseIndex) = min(coreTargetKd);
        fractionQuartetCoreLowTargetKd(caseIndex) = mean(coreLowTarget);
        fractionQuartetCoreNearDetuning(caseIndex) = mean(coreNearDetuning);
        numberZeroTargets(caseIndex) = nnz(quartet.zeroTarget);
        numberCoreQuartets(caseIndex) = nnz(coreMask);
        maximumCollisionResidual(caseIndex) = max(collisionResidual);

        coreRows = quartet(coreMask, :);
        coreRows = sortrows(coreRows, 'relativeDetuning', 'ascend');
        coreRows = coreRows(1:min(8, height(coreRows)), :);
        coreRows = addvars(coreRows, ...
            repmat(bands(bandIndex).name, height(coreRows), 1), ...
            repmat(D, height(coreRows), 1), ...
            'Before', 1, 'NewVariableNames', {'bandName', 'kpDepth'});
        criticalTables{caseIndex} = coreRows;
    end
end

summary = table(bandName, kpDepth, qMin, qMax, ...
    repmat(numberOfWavenumbers, numberOfCases, 1), gridStep, ...
    minimumPrimaryKd, minimumTriadSumRelative, ...
    minimumTriadDifferenceRelative, minimumQuartetRawRelative, ...
    minimumQuartetCoreRelative, quartetCoreP01Relative, ...
    minimumQuartetCoreRelativeBeta, minimumQuartetCoreAbsTargetKd, ...
    fractionQuartetCoreLowTargetKd, fractionQuartetCoreNearDetuning, ...
    numberZeroTargets, numberCoreQuartets, maximumCollisionResidual, ...
    'VariableNames', {'bandName', 'kpDepth', 'qMin', 'qMax', ...
    'numberOfWavenumbers', 'gridStep', 'minimumPrimaryKd', ...
    'minimumTriadSumRelative', 'minimumTriadDifferenceRelative', ...
    'minimumQuartetRawRelative', 'minimumQuartetCoreRelative', ...
    'quartetCoreP01Relative', 'minimumQuartetCoreRelativeBeta', ...
    'minimumQuartetCoreAbsTargetKd', ...
    'fractionQuartetCoreLowTargetKd', ...
    'fractionQuartetCoreNearDetuning', 'numberZeroTargets', ...
    'numberCoreQuartets', 'maximumCollisionResidual'});

criticalTargets = vertcat(criticalTables{:});
summaryPath = fullfile(thisDirectory, ...
    'finite_depth_unidirectional_detuning_atlas_summary.csv');
criticalPath = fullfile(thisDirectory, ...
    'finite_depth_unidirectional_detuning_atlas_critical_targets.csv');
figurePath = fullfile(thisDirectory, ...
    'finite_depth_unidirectional_detuning_atlas.png');
writetable(summary, summaryPath);
writetable(criticalTargets, criticalPath);
make_summary_figure(summary, bands, depthValues, depthLabels, figurePath);

assert(all(summary.kpDepth >= 0.6 | isinf(summary.kpDepth)), ...
    'finite_depth_atlas:scope', 'A scan case fell below k_p*d=0.6.');
assert(max(summary.maximumCollisionResidual) < 1e-12, ...
    'finite_depth_atlas:collisionResidual', ...
    'Exact collision detunings are not numerically zero.');
assert(all(isfinite(summary.minimumQuartetCoreRelative)), ...
    'finite_depth_atlas:nonfiniteQuartet', ...
    'The non-diagonal quartet audit contains nonfinite detunings.');

fprintf('Finite-depth unidirectional detuning atlas\n');
fprintf('  scope: k_p*d >= 0.6; %d bands x %d depths\n', ...
    numel(bands), numel(depthValues));
fprintf('  summary: %s\n', summaryPath);
fprintf('  critical targets: %s\n', criticalPath);
fprintf('  figure: %s\n', figurePath);
fprintf('  maximum exact-collision residual / omega_p: %.3e\n', ...
    max(summary.maximumCollisionResidual));
fprintf('PASS\n');
end

function value = percentile(data, percentage)
data = sort(data(:));
if isempty(data)
    value = nan;
    return;
end
position = 1 + (numel(data) - 1) .* percentage ./ 100;
lowerIndex = floor(position);
upperIndex = ceil(position);
if lowerIndex == upperIndex
    value = data(lowerIndex);
else
    fraction = position - lowerIndex;
    value = (1 - fraction) .* data(lowerIndex) + ...
        fraction .* data(upperIndex);
end
end

function make_summary_figure(summary, bands, depthValues, depthLabels, path)
figureHandle = figure('Color', 'w', 'Position', [100, 100, 1250, 850]);
layout = tiledlayout(2, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');
colors = lines(numel(bands));
x = 1:numel(depthValues);

nexttile;
hold on;
for bandIndex = 1:numel(bands)
    rows = summary.bandName == bands(bandIndex).name;
    y = summary.minimumTriadDifferenceRelative(rows);
    semilogy(x, max(y, 1e-16), 'o-', 'Color', colors(bandIndex, :), ...
        'LineWidth', 1.3, 'DisplayName', bands(bandIndex).name);
end
hold off;
grid on;
ylabel('minimum relative |Delta_3 difference|');
title('Triad normal-form conditioning');
legend('Location', 'best');
apply_depth_ticks(x, depthLabels);

nexttile;
hold on;
for bandIndex = 1:numel(bands)
    rows = summary.bandName == bands(bandIndex).name;
    y = summary.minimumQuartetCoreRelative(rows);
    semilogy(x, max(y, 1e-16), 'o-', 'Color', colors(bandIndex, :), ...
        'LineWidth', 1.3, 'DisplayName', bands(bandIndex).name);
end
hold off;
grid on;
ylabel('minimum core relative |Delta_4|');
title('Quartets outside collision neighborhood');
apply_depth_ticks(x, depthLabels);

nexttile;
hold on;
for bandIndex = 1:numel(bands)
    rows = summary.bandName == bands(bandIndex).name;
    y = summary.quartetCoreP01Relative(rows);
    semilogy(x, max(y, 1e-16), 'o-', 'Color', colors(bandIndex, :), ...
        'LineWidth', 1.3, 'DisplayName', bands(bandIndex).name);
end
hold off;
grid on;
ylabel('1st percentile core relative |Delta_4|');
title('Bulk near-resonance measure');
apply_depth_ticks(x, depthLabels);

nexttile;
hold on;
for bandIndex = 1:numel(bands)
    rows = summary.bandName == bands(bandIndex).name;
    y = summary.fractionQuartetCoreLowTargetKd(rows);
    plot(x, y, 'o-', 'Color', colors(bandIndex, :), ...
        'LineWidth', 1.3, 'DisplayName', bands(bandIndex).name);
end
hold off;
grid on;
ylabel('fraction with |K|d < 0.6');
title('Generated low-wavenumber targets');
apply_depth_ticks(x, depthLabels);

xlabel(layout, 'peak depth k_p d');
title(layout, ...
    'Finite-depth unidirectional small-denominator atlas (k_p d >= 0.6)');
exportgraphics(figureHandle, path, 'Resolution', 180);
close(figureHandle);
end

function apply_depth_ticks(x, labels)
xticks(x);
xticklabels(labels);
xlim([x(1), x(end)]);
end
