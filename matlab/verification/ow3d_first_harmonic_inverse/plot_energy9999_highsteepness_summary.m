% Cross-case figures for the 99.99% complete phase-1 energy pilot.

here = fileparts(mfilename('fullpath'));
akpValues = [0.12,0.15,0.18];
caseDirs = compose('energy9999_alpha8_akp%03d_kd5_step01200', ...
    round(100.*akpValues));
kp = 0.02790;
focusX = 11530.433252;
lambda = 2*pi/kp;
routeNames = ["raw phase-1","finite-depth C31", ...
    "deep-water Janssen","original Creamer"];
colors = [0.05 0.25 0.80;0.82 0.12 0.12; ...
    0.52 0.18 0.70;0.90 0.47 0.05];
styles = {'-','--','-.',':'};

metricRows = cell(numel(akpValues),1);
supportRows = cell(numel(akpValues),1);
waveformTables = cell(numel(akpValues),1);
spectrumTables = cell(numel(akpValues),1);
for caseIndex=1:numel(akpValues)
    outputDir = fullfile(here,'outputs',caseDirs{caseIndex});
    waveformTables{caseIndex} = readtable(fullfile(outputDir, ...
        'eta22_transform_comparison_waveforms.csv'));
    spectrumTables{caseIndex} = readtable(fullfile(outputDir, ...
        'eta22_transform_comparison_spectra.csv'));
    metrics = readtable(fullfile(outputDir,'eta22_comparison_metrics.csv'));
    support = readtable(fullfile(outputDir, ...
        'phase1_energy9999_support_selection.csv'));
    wanted = ismember(metrics.route,[ ...
        "mf12_from_uncorrected_eta1", ...
        "mf12_from_inverse_c", ...
        "mf12_from_deepwater_janssen_inverse", ...
        "mf12_from_original_creamer_phase1_inverse"]);
    selected = metrics(wanted,:);
    selected.Akp(:) = akpValues(caseIndex);
    selected.inputBinCount(:) = support.inputBinCount(1);
    selected.inputUpperKOverKp(:) = support.inputUpperKOverKp(1);
    metricRows{caseIndex} = selected;
    supportRows{caseIndex} = support;
end
combinedMetrics = vertcat(metricRows{:});
combinedSupport = vertcat(supportRows{:});
summaryDir = fullfile(here,'outputs','energy9999_highsteepness_summary');
if ~isfolder(summaryDir), mkdir(summaryDir); end
writetable(combinedMetrics,fullfile(summaryDir, ...
    'energy9999_eta22_metrics_all_cases.csv'));
writetable(combinedSupport,fullfile(summaryDir, ...
    'energy9999_support_all_cases.csv'));

fig = figure('Color','w','Position',[60 40 1550 1150]);
tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
for caseIndex=1:numel(akpValues)
    t = waveformTables{caseIndex};
    mask = abs(t.x_m-focusX)<=lambda;
    xp = (t.x_m(mask)-focusX)./lambda;
    ow3d = t.eta2_ow3d_cutoff5_m(mask);
    candidates = [t.eta22_raw_eta1_cutoff5_m(mask), ...
        t.eta22_finite_depth_c31_inverse_cutoff5_m(mask), ...
        t.eta22_deepwater_janssen_inverse_cutoff5_m(mask), ...
        t.eta22_original_creamer_phase1_inverse_cutoff5_m(mask)];
    nexttile;
    plot(xp,ow3d,'k','LineWidth',1.8); hold on;
    for routeIndex=1:4
        plot(xp,candidates(:,routeIndex),styles{routeIndex}, ...
            'Color',colors(routeIndex,:),'LineWidth',1.3);
    end
    grid on; box on; xlim([-1 1]); ylabel('\eta_{22} (m)');
    support = supportRows{caseIndex};
    title(sprintf('Ak_p=%.2f, N=%d, upper=%.2fk_p', ...
        akpValues(caseIndex),support.inputBinCount(1), ...
        support.inputUpperKOverKp(1)));
    if caseIndex==1
        legend(['OW3D phase-2',routeNames],'Location','best');
    end
    if caseIndex==3, xlabel('(x-x_{focus})/\lambda_p'); end

    nexttile;
    for routeIndex=1:4
        plot(xp,candidates(:,routeIndex)-ow3d,styles{routeIndex}, ...
            'Color',colors(routeIndex,:),'LineWidth',1.3); hold on;
    end
    grid on; box on; xlim([-1 1]); ylabel('prediction - OW3D (m)');
    title('Unfitted residual');
    if caseIndex==1, legend(routeNames,'Location','best'); end
    if caseIndex==3, xlabel('(x-x_{focus})/\lambda_p'); end
end
exportgraphics(fig,fullfile(summaryDir, ...
    'energy9999_highsteepness_waveforms.png'),'Resolution',220);
close(fig);

fig = figure('Color','w','Position',[60 40 1450 1050]);
tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
for caseIndex=1:numel(akpValues)
    t = spectrumTables{caseIndex};
    mask = t.kOverKp>0 & t.kOverKp<=5;
    peak = max(t.ow3dAmplitude(mask));
    nexttile;
    semilogy(t.kOverKp(mask),t.ow3dAmplitude(mask),'k','LineWidth',1.8); hold on;
    columns = {'rawEta1Amplitude','finiteDepthC31InverseAmplitude', ...
        'deepwaterJanssenInverseAmplitude','originalCreamerInverseAmplitude'};
    for routeIndex=1:4
        semilogy(t.kOverKp(mask),t.(columns{routeIndex})(mask), ...
            styles{routeIndex},'Color',colors(routeIndex,:),'LineWidth',1.3);
    end
    grid on; box on; xlim([0 5]); ylim([max(peak*1e-4,realmin),peak*2]);
    ylabel('amplitude (m)'); title(sprintf('Ak_p=%.2f',akpValues(caseIndex)));
    if caseIndex==1, legend(['OW3D phase-2',routeNames],'Location','best'); end
    if caseIndex==3, xlabel('k/k_p'); end
end
exportgraphics(fig,fullfile(summaryDir, ...
    'energy9999_highsteepness_spectra.png'),'Resolution',220);
close(fig);

fig = figure('Color','w','Position',[80 80 1200 650]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;
for routeIndex=1:4
    route = ["mf12_from_uncorrected_eta1", ...
        "mf12_from_inverse_c", ...
        "mf12_from_deepwater_janssen_inverse", ...
        "mf12_from_original_creamer_phase1_inverse"];
    mask = combinedMetrics.route==route(routeIndex);
    plot(combinedMetrics.Akp(mask),100.*combinedMetrics.relativeL2Full(mask), ...
        [styles{routeIndex} 'o'],'Color',colors(routeIndex,:), ...
        'LineWidth',1.4,'MarkerSize',7); hold on;
end
grid on; box on; xlabel('Ak_p'); ylabel('eta22 full relative L2 (%)');
title('99.99% phase-1 support'); legend(routeNames,'Location','best');
nexttile;
plot(combinedSupport.Akp,combinedSupport.inputBinCount,'o-', ...
    'Color',[0.05 0.25 0.80],'LineWidth',1.5,'MarkerSize',7); hold on;
yyaxis right;
plot(combinedSupport.Akp,combinedSupport.inputUpperKOverKp,'s--', ...
    'Color',[0.82 0.12 0.12],'LineWidth',1.5,'MarkerSize',7);
ylabel('input upper k/k_p');
yyaxis left; ylabel('input bin count');
grid on; box on; xlabel('Ak_p'); title('Support selected without eta22');
exportgraphics(fig,fullfile(summaryDir, ...
    'energy9999_highsteepness_metrics.png'),'Resolution',220);
close(fig);

fprintf('Wrote 99.99%% high-steepness summary to %s\n',summaryDir);
