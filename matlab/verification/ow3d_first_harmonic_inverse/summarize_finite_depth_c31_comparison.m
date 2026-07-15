% Compare the same C31 inverse workflow at kp*h=1 and kp*h=5.
% These are external diagnostics, not fits and not proof of perturbation order.

close all;
here = fileparts(mfilename('fullpath'));
outputRoot = fullfile(here,'outputs');
outputDir = fullfile(outputRoot,'finite_depth_c31_comparison');
if ~isfolder(outputDir), mkdir(outputDir); end

akpValues = [0.10,0.12,0.15,0.18];
kdValues = [1,5];
rows = cell(numel(akpValues)*numel(kdValues),1);
rowIndex = 0;
for kdIndex = 1:numel(kdValues)
    kd = kdValues(kdIndex);
    for akpIndex = 1:numel(akpValues)
        Akp = akpValues(akpIndex);
        rowIndex = rowIndex+1;
        caseDir = sprintf('energy9999_alpha8_akp%03d_kd%d_step01200', ...
            round(100*Akp),kd);
        casePath = fullfile(outputRoot,caseDir);
        eta22 = readtable(fullfile(casePath,'eta22_comparison_metrics.csv'));
        eta33 = readtable(fullfile(casePath,'eta33_c31_metrics.csv'));
        inverse = readtable(fullfile(casePath,'c31_inverse_summary.csv'));
        support = readtable(fullfile(casePath, ...
            'phase1_energy9999_support_selection.csv'));
        raw22 = eta22(eta22.route=="mf12_from_uncorrected_eta1",:);
        c3122 = eta22(eta22.route=="mf12_from_inverse_c",:);
        raw33 = eta33(eta33.route=="mf12_eta33_from_raw_phase1",:);
        c3133 = eta33(eta33.route=="mf12_eta33_from_c31_inverse",:);
        rows{rowIndex} = table(Akp,kd,support.inputBinCount(1), ...
            support.inputUpperKOverKp(1),inverse.c31RelativeToC(1), ...
            inverse.oneStepToConvergedRelativeL2(1), ...
            inverse.inverseIterations(1),inverse.inverseResidual(1), ...
            raw22.relativeL2Full(1),c3122.relativeL2Full(1), ...
            raw22.relativeL2Focus(1),c3122.relativeL2Focus(1), ...
            raw33.relativeL2Band(1),c3133.relativeL2Band(1), ...
            raw33.relativeL2FocusBand(1),c3133.relativeL2FocusBand(1), ...
            raw33.relativeL2FullPhase3Sector(1), ...
            c3133.relativeL2FullPhase3Sector(1), ...
            raw33.phase3BandEnergyFraction(1), ...
            'VariableNames',{'Akp','kd','inputBinCount', ...
            'inputUpperKOverKp','c31RelativeToC', ...
            'oneStepToConvergedRelativeL2','inverseIterations', ...
            'inverseResidual','eta22RawRelativeL2','eta22C31RelativeL2', ...
            'eta22RawFocusRelativeL2','eta22C31FocusRelativeL2', ...
            'eta33RawBandRelativeL2','eta33C31BandRelativeL2', ...
            'eta33RawFocusBandRelativeL2','eta33C31FocusBandRelativeL2', ...
            'eta33RawFullSectorRelativeL2','eta33C31FullSectorRelativeL2', ...
            'phase3BandEnergyFraction'});
    end
end
metrics = vertcat(rows{:});
metrics.eta22C31ChangePercent = 100.*( ...
    metrics.eta22C31RelativeL2./metrics.eta22RawRelativeL2-1);
metrics.eta33C31ChangePercent = 100.*( ...
    metrics.eta33C31BandRelativeL2./metrics.eta33RawBandRelativeL2-1);
writetable(metrics,fullfile(outputDir,'finite_depth_c31_metrics.csv'));

fig = figure('Color','w','Position',[60 40 1500 980]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
styles = {'o-','s--'};
c31Styles = {'o-.','s-.'};
colors = [0.05 0.25 0.80;0.82 0.12 0.12];
for kdIndex = 1:numel(kdValues)
    kd = kdValues(kdIndex);
    selected = metrics(metrics.kd==kd,:);
    nexttile(1); hold on;
    plot(selected.Akp,100*selected.eta22RawRelativeL2,styles{kdIndex}, ...
        'Color',colors(kdIndex,:),'LineWidth',1.4,'MarkerSize',7);
    nexttile(2); hold on;
    plot(selected.Akp,100*selected.eta22C31RelativeL2,styles{kdIndex}, ...
        'Color',colors(kdIndex,:),'LineWidth',1.4,'MarkerSize',7);
    nexttile(3); hold on;
    plot(selected.Akp,100*selected.eta33RawBandRelativeL2,styles{kdIndex}, ...
        'Color',colors(kdIndex,:),'LineWidth',1.4,'MarkerSize',7);
    nexttile(3);
    plot(selected.Akp,100*selected.eta33C31BandRelativeL2, ...
        c31Styles{kdIndex},'Color',colors(kdIndex,:), ...
        'LineWidth',1.4,'MarkerSize',7);
    nexttile(4); hold on;
    plot(selected.Akp,100*selected.c31RelativeToC,styles{kdIndex}, ...
        'Color',colors(kdIndex,:),'LineWidth',1.4,'MarkerSize',7);
end
nexttile(1); grid on; box on;
xlabel('Ak_p'); ylabel('relative L2 (%)'); title('eta22 from raw phase-1');
legend('k_ph=1','k_ph=5','Location','northwest');
nexttile(2); grid on; box on;
xlabel('Ak_p'); ylabel('relative L2 (%)'); title('eta22 after C31 inverse');
legend('k_ph=1','k_ph=5','Location','northwest');
nexttile(3); grid on; box on;
xlabel('Ak_p'); ylabel('relative L2 in 2.5<=k/k_p<=6 (%)');
title('eta33: raw (solid) and C31 (dash-dot)');
legend('raw, k_ph=1','C31, k_ph=1','raw, k_ph=5', ...
    'C31, k_ph=5','Location','northwest');
nexttile(4); grid on; box on;
xlabel('Ak_p'); ylabel('||C31(c)||/||c|| (%)');
title('Coordinate correction strength');
legend('k_ph=1','k_ph=5','Location','northwest');
exportgraphics(fig,fullfile(outputDir, ...
    'finite_depth_c31_error_comparison.png'),'Resolution',220);
close(fig);

fig = figure('Color','w','Position',[70 50 1450 650]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;
for kdIndex = 1:numel(kdValues)
    selected = metrics(metrics.kd==kdValues(kdIndex),:);
    plot(selected.Akp,selected.inverseIterations,styles{kdIndex}, ...
        'Color',colors(kdIndex,:),'LineWidth',1.4,'MarkerSize',7); hold on;
end
grid on; box on; xlabel('Ak_p'); ylabel('Picard iterations');
title('Undamped inverse convergence');
legend('k_ph=1','k_ph=5','Location','northwest');
nexttile;
for kdIndex = 1:numel(kdValues)
    selected = metrics(metrics.kd==kdValues(kdIndex),:);
    plot(selected.Akp,100*selected.phase3BandEnergyFraction, ...
        styles{kdIndex},'Color',colors(kdIndex,:), ...
        'LineWidth',1.4,'MarkerSize',7); hold on;
end
grid on; box on; xlabel('Ak_p');
ylabel('phase-3 energy retained in 2.5<=k/k_p<=6 (%)');
title('Fixed eta33 band is not depth-neutral');
legend('k_ph=1','k_ph=5','Location','southeast');
exportgraphics(fig,fullfile(outputDir, ...
    'finite_depth_c31_convergence_and_band_energy.png'),'Resolution',220);
close(fig);

disp(metrics);
fprintf('Outputs: %s\n',outputDir);
