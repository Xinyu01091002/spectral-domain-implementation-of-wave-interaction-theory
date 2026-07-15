% Akp=0.18 input-support sensitivity at nominal linear focus. Compare the
% agreed 99.99% rule with a stricter 99.999% complete phase-1 energy rule.

close all;
here = fileparts(mfilename('fullpath'));
outputRoot = fullfile(here,'outputs');
summaryDir = fullfile(outputRoot,'energy9999_time_comparison');
if ~isfolder(summaryDir), mkdir(summaryDir); end

caseDirs = ["energy9999_alpha8_akp018_kd5_step01200", ...
    "energy99999_alpha8_akp018_kd5_step01200"];
labels = ["99.99% (N=287)","99.999% (N=338)"];
waveforms = cell(2,1);
metricCells = cell(2,1);
supportCells = cell(2,1);
for supportIndex=1:2
    outputDir = fullfile(outputRoot,caseDirs(supportIndex));
    waveforms{supportIndex} = readtable(fullfile(outputDir, ...
        'eta22_three_way_waveforms.csv'));
    metrics = readtable(fullfile(outputDir,'eta22_comparison_metrics.csv'));
    wanted = ismember(metrics.route,["mf12_from_uncorrected_eta1", ...
        "mf12_from_inverse_c"]);
    metrics = metrics(wanted,:);
    metrics.supportDefinition(:) = labels(supportIndex);
    metricCells{supportIndex} = metrics;
    support = readtable(fullfile(outputDir, ...
        'phase1_energy9999_support_selection.csv'));
    support.supportDefinition(:) = labels(supportIndex);
    supportCells{supportIndex} = support;
end
metrics = vertcat(metricCells{:});
support = vertcat(supportCells{:});
writetable(metrics,fullfile(summaryDir, ...
    'akp018_eta22_support_sensitivity_metrics.csv'));
writetable(support,fullfile(summaryDir, ...
    'akp018_phase1_support_sensitivity.csv'));

kp = 0.02790;
lambda = 2*pi/kp;
focusX = 11530.433252;
t0 = waveforms{1};
t1 = waveforms{2};
mask = abs(t0.x_m-focusX)<=0.6*lambda;
xp = (t0.x_m(mask)-focusX)./lambda;
ow3d = t0.eta2_ow3d_cutoff5_m(mask);

fig = figure('Color','w','Position',[80 70 1450 680]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;
plot(xp,ow3d,'k','LineWidth',1.9); hold on;
plot(xp,t0.eta22_mf12_uncorrected_cutoff5_m(mask),'-', ...
    'Color',[0.05 0.25 0.80],'LineWidth',1.25);
plot(xp,t0.eta22_mf12_inverse_cutoff5_m(mask),'--', ...
    'Color',[0.82 0.12 0.12],'LineWidth',1.35);
plot(xp,t1.eta22_mf12_uncorrected_cutoff5_m(mask),'-.', ...
    'Color',[0.05 0.25 0.80],'LineWidth',1.35);
plot(xp,t1.eta22_mf12_inverse_cutoff5_m(mask),':', ...
    'Color',[0.82 0.12 0.12],'LineWidth',1.6);
grid on; box on; xlim([-0.6 0.6]);
xlabel('(x-x_{focus})/\lambda_p'); ylabel('\eta_2 (m)');
title('Ak_p=0.18, linear focus: input-support sensitivity');
legend('OW3D phase-2','raw 99.99%','C31 99.99%', ...
    'raw 99.999%','C31 99.999%','Location','best');

nexttile;
plot(xp,t0.eta22_mf12_uncorrected_cutoff5_m(mask)-ow3d,'-', ...
    'Color',[0.05 0.25 0.80],'LineWidth',1.25); hold on;
plot(xp,t0.eta22_mf12_inverse_cutoff5_m(mask)-ow3d,'--', ...
    'Color',[0.82 0.12 0.12],'LineWidth',1.35);
plot(xp,t1.eta22_mf12_uncorrected_cutoff5_m(mask)-ow3d,'-.', ...
    'Color',[0.05 0.25 0.80],'LineWidth',1.35);
plot(xp,t1.eta22_mf12_inverse_cutoff5_m(mask)-ow3d,':', ...
    'Color',[0.82 0.12 0.12],'LineWidth',1.6);
grid on; box on; xlim([-0.6 0.6]);
xlabel('(x-x_{focus})/\lambda_p'); ylabel('prediction - OW3D (m)');
title(sprintf('full L2: raw %.2f%% -> %.2f%%; C31 %.2f%% -> %.2f%%', ...
    100*metrics.relativeL2Full(metrics.supportDefinition==labels(1) & ...
    metrics.route=="mf12_from_uncorrected_eta1"), ...
    100*metrics.relativeL2Full(metrics.supportDefinition==labels(2) & ...
    metrics.route=="mf12_from_uncorrected_eta1"), ...
    100*metrics.relativeL2Full(metrics.supportDefinition==labels(1) & ...
    metrics.route=="mf12_from_inverse_c"), ...
    100*metrics.relativeL2Full(metrics.supportDefinition==labels(2) & ...
    metrics.route=="mf12_from_inverse_c")));
legend('raw 99.99%','C31 99.99%','raw 99.999%', ...
    'C31 99.999%','Location','best');
exportgraphics(fig,fullfile(summaryDir, ...
    'akp018_eta22_support_sensitivity.png'),'Resolution',220);
close(fig);

fprintf('Wrote support sensitivity to %s\n',summaryDir);
