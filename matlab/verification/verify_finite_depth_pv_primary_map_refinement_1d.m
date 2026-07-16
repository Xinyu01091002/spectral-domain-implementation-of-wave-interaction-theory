% Resolution refinement of the complete finite-depth continuous-density PV map.
%
% This is a fixed-spectrum primary-map test, not a coherent waveform test:
% |c_j|^2 = S(k_j) dk changes with resolution, whereas the physical action
% density S(k) is held fixed.  The diagonal brackets are compared over all
% interior target nodes against one finer reference map.  This avoids the
% resolution-dependent coherent-sum normalization that can make a waveform
% comparison misleading.

scriptDirectory = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(scriptDirectory);
run(fullfile(matlabDirectory, 'setup_paths.m'));

g = 9.81;
kp = 1;
kpDepth = [0.6, 1, 2, 5];
support = [0.55, 1.45];
gridSizes = [33, 65, 129, 257];
referenceSize = gridSizes(end);

rowCount = numel(kpDepth) .* (numel(gridSizes) - 1);
depthColumn = zeros(rowCount, 1);
gridColumn = zeros(rowCount, 1);
etaRelativeRms = zeros(rowCount, 1);
phiRelativeRms = zeros(rowCount, 1);
etaPeakError = zeros(rowCount, 1);
phiPeakError = zeros(rowCount, 1);

figureHandle = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100, 100, 1050, 430]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
colors = lines(numel(kpDepth));
row = 0;

for depthIndex = 1:numel(kpDepth)
    h = kpDepth(depthIndex) ./ kp;
    maps = cell(size(gridSizes));
    grids = cell(size(gridSizes));
    for gridIndex = 1:numel(gridSizes)
        N = gridSizes(gridIndex);
        dk = diff(support) ./ N;
        k = support(1) + ((1:N) - 0.5) .* dk;
        actionDensity = exp(-0.5 .* ((k - kp) ./ 0.17) .^ 2) .* ...
            (1 + 0.12 .* (k - kp));
        phase = 0.35 .* (k - kp) + 0.2 .* (k - kp) .^ 2;
        c = sqrt(actionDensity .* dk) .* exp(1i .* phase);
        [~, ~, maps{gridIndex}] = ...
            janssen_fd_action_density_primary_map_1d( ...
            real(c), imag(c), k, support, g, h, kp);
        grids{gridIndex} = k;
    end

    referenceK = grids{end};
    referenceMap = maps{end};
    for gridIndex = 1:(numel(gridSizes) - 1)
        row = row + 1;
        k = grids{gridIndex};
        map = maps{gridIndex};
        etaReference = interp1(referenceK, referenceMap.etaBracket, ...
            k, 'pchip');
        phiReference = interp1(referenceK, referenceMap.phiSBracket, ...
            k, 'pchip');
        interior = k >= 0.60 & k <= 1.40;
        etaDifference = map.etaBracket(interior) - etaReference(interior);
        phiDifference = map.phiSBracket(interior) - phiReference(interior);
        depthColumn(row) = kpDepth(depthIndex);
        gridColumn(row) = gridSizes(gridIndex);
        etaRelativeRms(row) = rms(etaDifference) ./ ...
            max(rms(etaReference(interior)), eps);
        phiRelativeRms(row) = rms(phiDifference) ./ ...
            max(rms(phiReference(interior)), eps);
        [~, peakIndex] = min(abs(k - kp));
        etaPeakError(row) = abs(map.etaBracket(peakIndex) ...
            - etaReference(peakIndex));
        phiPeakError(row) = abs(map.phiSBracket(peakIndex) ...
            - phiReference(peakIndex));
    end
end

results = table(depthColumn, gridColumn, etaRelativeRms, ...
    phiRelativeRms, etaPeakError, phiPeakError, ...
    'VariableNames', {'kp_d', 'grid_size', 'eta_relative_rms', ...
    'phiS_relative_rms', 'eta_peak_absolute_error', ...
    'phiS_peak_absolute_error'});

nexttile;
hold on;
for depthIndex = 1:numel(kpDepth)
    mask = results.kp_d == kpDepth(depthIndex);
    loglog(results.grid_size(mask), results.eta_relative_rms(mask), ...
        '-o', 'LineWidth', 1.4, 'Color', colors(depthIndex, :), ...
        'DisplayName', sprintf('k_p d = %.1f', kpDepth(depthIndex)));
end
grid on;
xlabel('number of action-density bins');
ylabel('relative RMS error in eta bracket');
title(sprintf('Full PV primary map (reference N=%d)', referenceSize));
legend('Location', 'southwest');

nexttile;
hold on;
for depthIndex = 1:numel(kpDepth)
    mask = results.kp_d == kpDepth(depthIndex);
    loglog(results.grid_size(mask), results.phiS_relative_rms(mask), ...
        '-o', 'LineWidth', 1.4, 'Color', colors(depthIndex, :), ...
        'DisplayName', sprintf('k_p d = %.1f', kpDepth(depthIndex)));
end
grid on;
xlabel('number of action-density bins');
ylabel('relative RMS error in phiS bracket');
title('Fixed S(k); all interior target nodes');
legend('Location', 'southwest');

for depthIndex = 1:numel(kpDepth)
    mask = results.kp_d == kpDepth(depthIndex);
    assert(all(diff(results.eta_relative_rms(mask)) < 0), ...
        'finite_depth_pv_refinement:eta', ...
        'The full eta PV map does not improve monotonically.');
    assert(all(diff(results.phiS_relative_rms(mask)) < 0), ...
        'finite_depth_pv_refinement:phiS', ...
        'The full phiS PV map does not improve monotonically.');
end

csvPath = fullfile(scriptDirectory, ...
    'finite_depth_pv_primary_map_refinement_1d.csv');
pngPath = fullfile(scriptDirectory, ...
    'finite_depth_pv_primary_map_refinement_1d.png');
writetable(results, csvPath);
exportgraphics(figureHandle, pngPath, 'Resolution', 180);
close(figureHandle);
disp(results);
fprintf('Wrote %s\n', csvPath);
fprintf('Wrote %s\n', pngPath);
