% Compare the same 99.99% phase-1 support rule at nominal linear focus and
% at the maximum phase-1 envelope measured at the design focus location.

close all;
here = fileparts(mfilename('fullpath'));
outputRoot = fullfile(here,'outputs');
summaryDir = fullfile(outputRoot,'energy9999_time_comparison');
if ~isfolder(summaryDir), mkdir(summaryDir); end

akpValues = [0.12,0.15,0.18];
stepMatrix = [1200,1184;1200,1168;1200,1152];
timeNames = ["linear_focus","focus_envelope_max"];
routeKeys = ["mf12_from_uncorrected_eta1", ...
    "mf12_from_inverse_c", ...
    "mf12_from_deepwater_janssen_inverse", ...
    "mf12_from_original_creamer_phase1_inverse"];
routeNames = ["raw phase-1","finite-depth C31", ...
    "deep-water Janssen","original Creamer"];
colors = [0.05 0.25 0.80;0.82 0.12 0.12; ...
    0.52 0.18 0.70;0.90 0.47 0.05];
styles = {'-','--','-.',':'};
kp = 0.02790;
focusX = 11530.433252;
lambda = 2*pi/kp;

metricCells = cell(numel(akpValues)*2,1);
supportCells = cell(numel(akpValues)*2,1);
coverageCells = cell(numel(akpValues)*2,1);
waveforms = cell(numel(akpValues),2);
cellIndex = 0;
for caseIndex=1:numel(akpValues)
    for timeIndex=1:2
        cellIndex = cellIndex+1;
        step = stepMatrix(caseIndex,timeIndex);
        caseDir = sprintf('energy9999_alpha8_akp%03d_kd5_step%05d', ...
            round(100*akpValues(caseIndex)),step);
        outputDir = fullfile(outputRoot,caseDir);
        metrics = readtable(fullfile(outputDir, ...
            'eta22_comparison_metrics.csv'));
        support = readtable(fullfile(outputDir, ...
            'phase1_energy9999_support_selection.csv'));
        waveforms{caseIndex,timeIndex} = readtable(fullfile(outputDir, ...
            'eta22_transform_comparison_waveforms.csv'));
        spectra = readtable(fullfile(outputDir, ...
            'eta22_three_way_spectra.csv'));
        metrics = metrics(ismember(metrics.route,routeKeys),:);
        metrics.Akp(:) = akpValues(caseIndex);
        metrics.step(:) = step;
        metrics.timeDefinition(:) = timeNames(timeIndex);
        metrics.inputBinCount(:) = support.inputBinCount(1);
        metrics.inputUpperKOverKp(:) = support.inputUpperKOverKp(1);
        metricCells{cellIndex} = metrics;
        support.step(:) = step;
        support.timeDefinition(:) = timeNames(timeIndex);
        supportCells{cellIndex} = support;
        q = spectra.kOverKp;
        energy = spectra.ow3dAmplitude.^2;
        positive = q>0;
        reachableUpperKOverKp = 2*support.inputUpperKOverKp(1);
        outsideReach = q>reachableUpperKOverKp;
        above5 = q>5;
        uncoveredWithin5 = q>reachableUpperKOverKp & q<=5;
        totalEnergy = sum(energy(positive));
        coverageCells{cellIndex} = table(akpValues(caseIndex),step, ...
            timeNames(timeIndex),q(end),reachableUpperKOverKp, ...
            sqrt(sum(energy(outsideReach))/totalEnergy), ...
            sum(energy(outsideReach))/totalEnergy, ...
            sqrt(sum(energy(above5))/totalEnergy), ...
            sum(energy(above5))/totalEnergy, ...
            sqrt(sum(energy(uncoveredWithin5))/totalEnergy), ...
            'VariableNames', {'Akp','step','timeDefinition', ...
            'nativeNyquistKOverKp','eta22ReachableUpperKOverKp', ...
            'ow3dRelativeNormOutsideReach', ...
            'ow3dEnergyFractionOutsideReach', ...
            'ow3dRelativeNormAbove5','ow3dEnergyFractionAbove5', ...
            'ow3dRelativeNormUncoveredWithin5'});
    end
end
allMetrics = vertcat(metricCells{:});
allSupport = vertcat(supportCells{:});
frequencyCoverage = vertcat(coverageCells{:});
writetable(allMetrics,fullfile(summaryDir, ...
    'eta22_metrics_linear_vs_envelope_max.csv'));
writetable(allSupport,fullfile(summaryDir, ...
    'phase1_support_linear_vs_envelope_max.csv'));
writetable(frequencyCoverage,fullfile(summaryDir, ...
    'eta22_reachable_frequency_coverage.csv'));

fig = figure('Color','w','Position',[50 30 1550 1180]);
tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
for caseIndex=1:numel(akpValues)
    for timeIndex=1:2
        t = waveforms{caseIndex,timeIndex};
        mask = abs(t.x_m-focusX)<=0.6*lambda;
        xp = (t.x_m(mask)-focusX)./lambda;
        ow3d = t.eta2_ow3d_cutoff5_m(mask);
        candidates = [t.eta22_raw_eta1_cutoff5_m(mask), ...
            t.eta22_finite_depth_c31_inverse_cutoff5_m(mask), ...
            t.eta22_deepwater_janssen_inverse_cutoff5_m(mask), ...
            t.eta22_original_creamer_phase1_inverse_cutoff5_m(mask)];
        nexttile;
        plot(xp,ow3d,'k','LineWidth',1.9); hold on;
        for routeIndex=1:4
            plot(xp,candidates(:,routeIndex),styles{routeIndex}, ...
                'Color',colors(routeIndex,:),'LineWidth',1.25);
        end
        grid on; box on; xlim([-0.6 0.6]); ylabel('\eta_2 (m)');
        step = stepMatrix(caseIndex,timeIndex);
        maskMetric = allMetrics.Akp==akpValues(caseIndex) & ...
            allMetrics.step==step;
        rawError = 100*allMetrics.relativeL2Full(maskMetric & ...
            allMetrics.route==routeKeys(1));
        c31Error = 100*allMetrics.relativeL2Full(maskMetric & ...
            allMetrics.route==routeKeys(2));
        title(sprintf('Ak_p=%.2f, %s step %d: L2 %.2f%% -> %.2f%%', ...
            akpValues(caseIndex),strrep(timeNames(timeIndex),'_',' '), ...
            step,rawError,c31Error));
        if caseIndex==1 && timeIndex==1
            legend(['OW3D phase-2',routeNames],'Location','best');
        end
        if caseIndex==numel(akpValues)
            xlabel('(x-x_{focus})/\lambda_p');
        end
    end
end
exportgraphics(fig,fullfile(summaryDir, ...
    'eta22_waveforms_linear_vs_envelope_max.png'),'Resolution',220);
close(fig);

fig = figure('Color','w','Position',[70 70 1350 650]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for timeIndex=1:2
    nexttile;
    for routeIndex=1:4
        mask = allMetrics.timeDefinition==timeNames(timeIndex) & ...
            allMetrics.route==routeKeys(routeIndex);
        plot(allMetrics.Akp(mask),100*allMetrics.relativeL2Full(mask), ...
            [styles{routeIndex} 'o'],'Color',colors(routeIndex,:), ...
            'LineWidth',1.4,'MarkerSize',7); hold on;
    end
    grid on; box on; xlabel('Ak_p'); ylabel('full relative L2 (%)');
    title(strrep(timeNames(timeIndex),'_',' '));
    if timeIndex==1, legend(routeNames,'Location','best'); end
end
exportgraphics(fig,fullfile(summaryDir, ...
    'eta22_metrics_linear_vs_envelope_max.png'),'Resolution',220);
close(fig);

fprintf('Wrote time comparison to %s\n',summaryDir);
