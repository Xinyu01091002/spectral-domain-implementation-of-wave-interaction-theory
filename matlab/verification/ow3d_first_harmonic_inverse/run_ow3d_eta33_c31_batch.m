% Run the MF12 eta33 comparison on the existing 99.99% linear-focus cases.

close all;
here = fileparts(mfilename('fullpath'));
outputRoot = fullfile(here,'outputs');
summaryDir = fullfile(outputRoot,'eta33_c31_summary');
if ~isfolder(summaryDir), mkdir(summaryDir); end
akpValues = [0.12,0.15,0.18];
caseDirs = compose('energy9999_alpha8_akp%03d_kd5_step01200', ...
    round(100*akpValues));

metricCells = cell(numel(akpValues),1);
waveforms = cell(numel(akpValues),1);
spectra = cell(numel(akpValues),1);
for caseIndex=1:numel(akpValues)
    casePath = fullfile(outputRoot,caseDirs{caseIndex});
    metricCells{caseIndex} = run_ow3d_eta33_c31_case(casePath);
    waveforms{caseIndex} = readtable(fullfile(casePath, ...
        'eta33_c31_waveforms.csv'));
    spectra{caseIndex} = readtable(fullfile(casePath, ...
        'eta33_c31_spectra.csv'));
end
metrics = vertcat(metricCells{:});
writetable(metrics,fullfile(summaryDir,'eta33_c31_metrics_all_cases.csv'));

fig = figure('Color','w','Position',[60 35 1500 1100]);
tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
kp = 0.02790;
focusX = 11530.433252;
lambda = 2*pi/kp;
for caseIndex=1:numel(akpValues)
    t = waveforms{caseIndex};
    mask = abs(t.x_m-focusX)<=0.6*lambda;
    xp = (t.x_m(mask)-focusX)/lambda;
    rawMetric = metrics(metrics.Akp==akpValues(caseIndex) & ...
        metrics.route=="mf12_eta33_from_raw_phase1",:);
    c31Metric = metrics(metrics.Akp==akpValues(caseIndex) & ...
        metrics.route=="mf12_eta33_from_c31_inverse",:);
    nexttile;
    plot(xp,t.ow3dEta33Band2p5to6_m(mask),'k','LineWidth',1.9); hold on;
    plot(xp,t.mf12Eta33RawBand2p5to6_m(mask),'-', ...
        'Color',[0.05 0.25 0.80],'LineWidth',1.35);
    plot(xp,t.mf12Eta33C31Band2p5to6_m(mask),'--', ...
        'Color',[0.82 0.12 0.12],'LineWidth',1.35);
    grid on; box on; xlim([-0.6 0.6]); ylabel('\eta_3 band (m)');
    title(sprintf('Ak_p=%.2f: eta33 band L2 %.2f%% -> %.2f%%', ...
        akpValues(caseIndex),100*rawMetric.relativeL2Band, ...
        100*c31Metric.relativeL2Band));
    if caseIndex==1
        legend('OW3D phase-3, 2.5<=k/k_p<=6', ...
            'MF12 eta33 from raw phase-1','MF12 eta33 from C31 c', ...
            'Location','best');
    end
    if caseIndex==numel(akpValues)
        xlabel('(x-x_{focus})/\lambda_p');
    end

    nexttile;
    plot(xp,t.mf12Eta33RawBand2p5to6_m(mask)- ...
        t.ow3dEta33Band2p5to6_m(mask),'-', ...
        'Color',[0.05 0.25 0.80],'LineWidth',1.35); hold on;
    plot(xp,t.mf12Eta33C31Band2p5to6_m(mask)- ...
        t.ow3dEta33Band2p5to6_m(mask),'--', ...
        'Color',[0.82 0.12 0.12],'LineWidth',1.35);
    grid on; box on; xlim([-0.6 0.6]);
    ylabel('prediction - OW3D (m)'); title('Unfitted residual');
    if caseIndex==1
        legend('raw phase-1','C31 inverse c','Location','best');
    end
    if caseIndex==numel(akpValues)
        xlabel('(x-x_{focus})/\lambda_p');
    end
end
exportgraphics(fig,fullfile(summaryDir, ...
    'eta33_c31_waveforms.png'),'Resolution',220);
close(fig);

fig = figure('Color','w','Position',[70 45 1450 1000]);
tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
for caseIndex=1:numel(akpValues)
    t = spectra{caseIndex};
    mask = t.kOverKp>0 & t.kOverKp<=10;
    peak = max(t.ow3dPhase3Amplitude(mask));
    nexttile;
    semilogy(t.kOverKp(mask),t.ow3dPhase3Amplitude(mask),'k', ...
        'LineWidth',1.8); hold on;
    semilogy(t.kOverKp(mask),t.mf12Eta33RawAmplitude(mask),'-', ...
        'Color',[0.05 0.25 0.80],'LineWidth',1.3);
    semilogy(t.kOverKp(mask),t.mf12Eta33C31Amplitude(mask),'--', ...
        'Color',[0.82 0.12 0.12],'LineWidth',1.3);
    xline(2.5,'k:','HandleVisibility','off');
    xline(6,'k:','HandleVisibility','off');
    grid on; box on; xlim([0 10]);
    ylim([max(peak*1e-7,realmin),peak*2]);
    ylabel('amplitude (m)'); title(sprintf('Ak_p=%.2f',akpValues(caseIndex)));
    if caseIndex==1
        legend('OW3D phase-3 sector','MF12 eta33 raw', ...
            'MF12 eta33 C31','Location','best');
    end
    if caseIndex==numel(akpValues), xlabel('k/k_p'); end
end
exportgraphics(fig,fullfile(summaryDir, ...
    'eta33_c31_spectra.png'),'Resolution',220);
close(fig);

fig = figure('Color','w','Position',[100 100 900 620]);
raw = metrics(metrics.route=="mf12_eta33_from_raw_phase1",:);
c31 = metrics(metrics.route=="mf12_eta33_from_c31_inverse",:);
plot(raw.Akp,100*raw.relativeL2Band,'o-', ...
    'Color',[0.05 0.25 0.80],'LineWidth',1.4,'MarkerSize',7); hold on;
plot(c31.Akp,100*c31.relativeL2Band,'s--', ...
    'Color',[0.82 0.12 0.12],'LineWidth',1.4,'MarkerSize',7);
grid on; box on; xlabel('Ak_p'); ylabel('eta33 band relative L2 (%)');
legend('raw phase-1','C31 inverse c','Location','best');
title('MF12 eta33 vs OW3D phase-3, 2.5<=k/k_p<=6');
exportgraphics(fig,fullfile(summaryDir, ...
    'eta33_c31_metrics.png'),'Resolution',220);
close(fig);

disp(metrics);
fprintf('Outputs: %s\n',summaryDir);
