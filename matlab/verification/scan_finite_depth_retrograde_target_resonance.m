function [curve, intersections] = ...
    scan_finite_depth_retrograde_target_resonance()
%SCAN_FINITE_DEPTH_RETROGRADE_TARGET_RESONANCE Repeated quartet root.
%   Finds the exact finite-depth resonance of two positive primary labels
%   k_1 and k_2=r*k_1 when r>2, so the cubic target K=2*k_1-k_2 is
%   negative. The resonance equation is
%
%     2*omega(k_1)-omega(r*k_1)-omega((r-2)*k_1) = 0.
%
%   This target is outside a forward-only retained-mode subspace even
%   though both supplied primaries are positive. No kernel is evaluated.

thisDirectory = fileparts(mfilename('fullpath'));
localDepth = logspace(log10(0.3), log10(30), 240).';
resonanceRatio = arrayfun(@repeated_resonance_ratio, localDepth);
residual = arrayfun(@resonance_equation, resonanceRatio, localDepth);
curve = table(localDepth, resonanceRatio, residual);
checkpointLocalDepth = [0.3, 0.4, 0.6, 0.8, 1, 1.5, 2, 3, 5, 10, inf].';
checkpointRatio = arrayfun(@repeated_resonance_ratio, ...
    checkpointLocalDepth);
checkpointResidual = arrayfun(@resonance_equation, checkpointRatio, ...
    checkpointLocalDepth);
checkpoints = table(checkpointLocalDepth, checkpointRatio, ...
    checkpointResidual);

depthValues = [0.6, 0.8, 1, 1.5, 2, 3, 5, 10, inf];
depthLabels = ["0.6", "0.8", "1", "1.5", "2", "3", "5", "10", ...
    "infinity"];
bands = struct( ...
    'name', {"narrow", "controlled_broad", "stress_broad"}, ...
    'qMin', {0.8, 0.675611, 0.5}, ...
    'qMax', {1.2, 1.294922, 1.5});

numberOfRows = numel(depthValues) .* numel(bands);
bandName = strings(numberOfRows, 1);
kpDepth = zeros(numberOfRows, 1);
primaryQ1 = zeros(numberOfRows, 1);
primaryQ2 = zeros(numberOfRows, 1);
targetQ = zeros(numberOfRows, 1);
localK1Depth = zeros(numberOfRows, 1);
ratio = zeros(numberOfRows, 1);
insideBand = false(numberOfRows, 1);
row = 0;
for bandIndex = 1:numel(bands)
    candidateQ1 = linspace(bands(bandIndex).qMin, ...
        bands(bandIndex).qMax, 301);
    for depthIndex = 1:numel(depthValues)
        row = row + 1;
        D = depthValues(depthIndex);
        if isinf(D)
            candidateRatio = repmat(9 ./ 4, size(candidateQ1));
        else
            candidateRatio = arrayfun(@(q1) ...
                repeated_resonance_ratio(q1 .* D), candidateQ1);
        end
        candidateQ2 = candidateQ1 .* candidateRatio;
        [bestQ2, bestIndex] = min(candidateQ2);
        bestQ1 = candidateQ1(bestIndex);
        bestRatio = candidateRatio(bestIndex);

        bandName(row) = bands(bandIndex).name;
        kpDepth(row) = D;
        primaryQ1(row) = bestQ1;
        primaryQ2(row) = bestQ2;
        targetQ(row) = 2 .* bestQ1 - bestQ2;
        localK1Depth(row) = bestQ1 .* D;
        ratio(row) = bestRatio;
        insideBand(row) = bestQ2 <= bands(bandIndex).qMax + 1e-12;
    end
end
intersections = table(bandName, kpDepth, primaryQ1, primaryQ2, targetQ, ...
    localK1Depth, ratio, insideBand);

curvePath = fullfile(thisDirectory, ...
    'finite_depth_retrograde_target_resonance_curve.csv');
intersectionPath = fullfile(thisDirectory, ...
    'finite_depth_retrograde_target_band_intersections.csv');
checkpointPath = fullfile(thisDirectory, ...
    'finite_depth_retrograde_target_resonance_checkpoints.csv');
figurePath = fullfile(thisDirectory, ...
    'finite_depth_retrograde_target_resonance.png');
writetable(curve, curvePath);
writetable(intersections, intersectionPath);
writetable(checkpoints, checkpointPath);
make_figure(curve, intersections, bands, depthValues, depthLabels, ...
    figurePath);

assert(max(abs(curve.residual)) < 5e-13, ...
    'retrograde_resonance:rootResidual', ...
    'The repeated-target resonance root is not accurate enough.');
assert(all(~intersections.insideBand( ...
    intersections.bandName ~= "stress_broad")), ...
    'retrograde_resonance:unexpectedBandIntersection', ...
    'A narrow or controlled broad band unexpectedly reaches r>2.');
assert(all(intersections.insideBand( ...
    intersections.bandName == "stress_broad")), ...
    'retrograde_resonance:missingStressIntersection', ...
    'The stress broad band must cover the retrograde target resonance.');

fprintf('Finite-depth retrograde repeated-target resonance\n');
fprintf('  curve: %s\n', curvePath);
fprintf('  band intersections: %s\n', intersectionPath);
fprintf('  checkpoints: %s\n', checkpointPath);
fprintf('  figure: %s\n', figurePath);
fprintf('  maximum root residual: %.3e\n', max(abs(curve.residual)));
fprintf('PASS\n');
end

function ratio = repeated_resonance_ratio(localDepth)
if isinf(localDepth)
    ratio = 9 ./ 4;
    return;
end
equation = @(r) resonance_equation(r, localDepth);
lower = 2 + 1e-10;
upper = 4;
assert(equation(lower) > 0 && equation(upper) < 0, ...
    'retrograde_resonance:rootBracket', ...
    'Could not bracket the retrograde resonance at k_1*d=%g.', ...
    localDepth);
ratio = fzero(equation, [lower, upper]);
end

function value = resonance_equation(ratio, localDepth)
if isinf(localDepth)
    value = 2 - sqrt(ratio) - sqrt(ratio - 2);
    return;
end
omega1 = sqrt(tanh(localDepth));
omega2 = sqrt(ratio .* tanh(ratio .* localDepth));
omegaTarget = sqrt((ratio - 2) .* ...
    tanh((ratio - 2) .* localDepth));
value = 2 .* omega1 - omega2 - omegaTarget;
end

function make_figure(curve, intersections, bands, depthValues, ...
    depthLabels, path)
figureHandle = figure('Color', 'w', 'Position', [100, 100, 1250, 520]);
layout = tiledlayout(1, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');

nexttile;
semilogx(curve.localDepth, curve.resonanceRatio, 'LineWidth', 1.6);
hold on;
yline(9 ./ 4, '--', 'deep-water 9/4', 'LineWidth', 1.1);
hold off;
grid on;
xlabel('local depth k_1 d');
ylabel('resonant ratio r_* = k_2/k_1');
title('Exact retrograde-target quartet');

nexttile;
hold on;
colors = lines(numel(bands));
x = 1:numel(depthValues);
for bandIndex = 1:numel(bands)
    rows = intersections.bandName == bands(bandIndex).name;
    normalizedSecondary = intersections.primaryQ2(rows) ./ ...
        bands(bandIndex).qMax;
    plot(x, normalizedSecondary, 'o-', 'LineWidth', 1.3, ...
        'Color', colors(bandIndex, :), ...
        'DisplayName', bands(bandIndex).name);
end
yline(1, '--k', 'band edge', 'LineWidth', 1.1, ...
    'HandleVisibility', 'off');
hold off;
grid on;
xticks(x);
xticklabels(depthLabels);
xlim([x(1), x(end)]);
xlabel('peak depth k_p d');
ylabel('minimum resonant k_2 / band maximum');
title('Whether each primary band reaches the resonance');
legend('Location', 'best');

title(layout, ...
    'Finite-depth repeated interaction with negative target K=2k_1-k_2');
exportgraphics(figureHandle, path, 'Resolution', 180);
close(figureHandle);
end
