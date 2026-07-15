% Compare eta33 C31 improvement at nominal linear focus and at the maximum
% phase-1 envelope measured at the design-focus location.

close all;
here = fileparts(mfilename('fullpath'));
outputRoot = fullfile(here,'outputs');
summaryDir = fullfile(outputRoot,'eta33_c31_summary');
if ~isfolder(summaryDir), mkdir(summaryDir); end
akpValues = [0.12,0.15,0.18];
stepMatrix = [1200,1184;1200,1168;1200,1152];
timeNames = ["linear_focus","focus_envelope_max"];

cells = cell(6,1);
cellIndex = 0;
for caseIndex=1:3
    for timeIndex=1:2
        cellIndex = cellIndex+1;
        caseDir = sprintf('energy9999_alpha8_akp%03d_kd5_step%05d', ...
            round(100*akpValues(caseIndex)),stepMatrix(caseIndex,timeIndex));
        t = readtable(fullfile(outputRoot,caseDir,'eta33_c31_metrics.csv'));
        t.timeDefinition(:) = timeNames(timeIndex);
        cells{cellIndex} = t;
    end
end
metrics = vertcat(cells{:});
writetable(metrics,fullfile(summaryDir, ...
    'eta33_c31_metrics_linear_vs_envelope_max.csv'));

fig = figure('Color','w','Position',[70 80 1350 650]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for timeIndex=1:2
    selected = metrics(metrics.timeDefinition==timeNames(timeIndex),:);
    raw = selected(selected.route=="mf12_eta33_from_raw_phase1",:);
    c31 = selected(selected.route=="mf12_eta33_from_c31_inverse",:);
    nexttile;
    plot(raw.Akp,100*raw.relativeL2Band,'o-', ...
        'Color',[0.05 0.25 0.80],'LineWidth',1.4,'MarkerSize',7); hold on;
    plot(c31.Akp,100*c31.relativeL2Band,'s--', ...
        'Color',[0.82 0.12 0.12],'LineWidth',1.4,'MarkerSize',7);
    grid on; box on; xlabel('Ak_p'); ylabel('eta33 band relative L2 (%)');
    title(strrep(timeNames(timeIndex),'_',' '));
    legend('raw phase-1','C31 inverse c','Location','best');
end
exportgraphics(fig,fullfile(summaryDir, ...
    'eta33_c31_metrics_linear_vs_envelope_max.png'),'Resolution',220);
close(fig);

disp(metrics);
fprintf('Outputs: %s\n',summaryDir);
