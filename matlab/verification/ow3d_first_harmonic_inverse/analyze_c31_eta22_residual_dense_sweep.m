% Dense low-to-high steepness audit of the remaining eta22 residual after
% finite-depth C31 inversion.  A pure fourth-order residual would have
% residual RMS ~ (Akp)^4 and residual/eta22 ~ (Akp)^2 in the low-Akp limit.
% This diagnostic does not identify the residual as eta42.

close all;
here = fileparts(mfilename('fullpath'));
outputRoot = fullfile(here,'outputs');
outputDir = fullfile(outputRoot,'c31_residual_order_dense_sweep');
if ~isfolder(outputDir), mkdir(outputDir); end

akpValues = (0.10:0.01:0.18).';
step = 1200;
kp = 0.02790;
lambda = 2*pi/kp;
rows = cell(numel(akpValues),1);
residualSpectra = cell(numel(akpValues),1);

for caseIndex = 1:numel(akpValues)
    Akp = akpValues(caseIndex);
    caseDir = sprintf('energy9999_alpha8_akp%03d_kd5_step%05d', ...
        round(100*Akp),step);
    casePath = fullfile(outputRoot,caseDir);
    waveforms = readtable(fullfile(casePath,'eta22_three_way_waveforms.csv'));
    spectra = readtable(fullfile(casePath,'sector_spectra.csv'));
    summary = readtable(fullfile(casePath,'phase_gate_summary.csv'));
    support = readtable(fullfile(casePath, ...
        'phase1_energy9999_support_selection.csv'));

    N = summary.fftNx(1);
    eta1Spectrum = complex(zeros(N,1));
    eta1Spectrum(1:height(spectra)) = 2*complex( ...
        spectra.eta1Real,spectra.eta1Imag);
    eta1Spectrum([1,N/2+1]) = 0;
    eta1 = real(ifft(eta1Spectrum))*N;
    [~,peakIndex] = max(abs(hilbert(eta1)));
    peakX = waveforms.x_m(peakIndex);
    focusMask = abs(waveforms.x_m-peakX)<=lambda;

    ow3d = waveforms.eta2_ow3d_cutoff5_m;
    rawResidual = ow3d-waveforms.eta22_mf12_uncorrected_cutoff5_m;
    c31Residual = ow3d-waveforms.eta22_mf12_inverse_cutoff5_m;
    residualSpectrum = 2*fft(c31Residual)/N;
    residualSpectrum(N/2+2:end) = 0;
    residualSpectra{caseIndex} = residualSpectrum(1:N/2+1);

    eta2Rms = rms(ow3d);
    rawResidualRms = rms(rawResidual);
    c31ResidualRms = rms(c31Residual);
    eta2PeakRms = rms(ow3d(focusMask));
    c31ResidualPeakRms = rms(c31Residual(focusMask));
    relativeResidual = c31ResidualRms/eta2Rms;
    relativePeakResidual = c31ResidualPeakRms/eta2PeakRms;
    rows{caseIndex} = table(Akp,support.inputBinCount(1), ...
        support.inputLowerKOverKp(1),support.inputUpperKOverKp(1), ...
        support.selectedEnergyFraction(1),peakX,eta2Rms,rawResidualRms, ...
        c31ResidualRms,eta2PeakRms,c31ResidualPeakRms,relativeResidual, ...
        relativePeakResidual,relativeResidual/Akp^2, ...
        relativePeakResidual/Akp^2, ...
        'VariableNames',{'Akp','inputBinCount','inputLowerKOverKp', ...
        'inputUpperKOverKp','selectedEnergyFraction','eta1PeakX', ...
        'eta2RmsFull','rawResidualRmsFull','c31ResidualRmsFull', ...
        'eta2RmsPeak','c31ResidualRmsPeak','relativeC31Full', ...
        'relativeC31Peak','relativeC31OverAkpSquaredFull', ...
        'relativeC31OverAkpSquaredPeak'});
end
metrics = vertcat(rows{:});
writetable(metrics,fullfile(outputDir,'c31_eta22_dense_metrics.csv'));

rangeNames = ["low_010_014";"middle_012_016";"high_015_018"; ...
    "all_010_018"];
rangeBounds = [0.10,0.14;0.12,0.16;0.15,0.18;0.10,0.18];
rangeRows = cell(size(rangeBounds,1),1);
for rangeIndex = 1:size(rangeBounds,1)
    mask = metrics.Akp>=rangeBounds(rangeIndex,1) & ...
        metrics.Akp<=rangeBounds(rangeIndex,2);
    rangeRows{rangeIndex} = table(rangeNames(rangeIndex), ...
        rangeBounds(rangeIndex,1),rangeBounds(rangeIndex,2),sum(mask), ...
        loglog_slope(metrics.Akp(mask),metrics.eta2RmsFull(mask)), ...
        loglog_slope(metrics.Akp(mask),metrics.rawResidualRmsFull(mask)), ...
        loglog_slope(metrics.Akp(mask),metrics.c31ResidualRmsFull(mask)), ...
        loglog_slope(metrics.Akp(mask),metrics.relativeC31Full(mask)), ...
        loglog_slope(metrics.Akp(mask),metrics.c31ResidualRmsPeak(mask)), ...
        'VariableNames',{'rangeName','AkpMin','AkpMax','pointCount', ...
        'eta2FullSlope','rawResidualFullSlope','c31ResidualFullSlope', ...
        'relativeC31FullSlope','c31ResidualPeakSlope'});
end
rangeSlopes = vertcat(rangeRows{:});
writetable(rangeSlopes,fullfile(outputDir,'c31_eta22_dense_range_slopes.csv'));

pairRows = cell(numel(akpValues)-1,1);
for pairIndex = 1:numel(akpValues)-1
    i = pairIndex; j = pairIndex+1;
    r1 = residualSpectra{i}; r2 = residualSpectra{j};
    count = min(numel(r1),numel(r2));
    r1 = r1(1:count); r2 = r2(1:count);
    coherence = abs(r1'*r2)/max(norm(r1)*norm(r2),eps);
    observedRatio = metrics.c31ResidualRmsFull(j)/ ...
        metrics.c31ResidualRmsFull(i);
    fourthOrderRatio = (akpValues(j)/akpValues(i))^4;
    pairRows{pairIndex} = table(akpValues(i),akpValues(j), ...
        mean(akpValues([i,j])), ...
        local_slope(akpValues(i),akpValues(j), ...
        metrics.eta2RmsFull(i),metrics.eta2RmsFull(j)), ...
        local_slope(akpValues(i),akpValues(j), ...
        metrics.c31ResidualRmsFull(i),metrics.c31ResidualRmsFull(j)), ...
        local_slope(akpValues(i),akpValues(j), ...
        metrics.relativeC31Full(i),metrics.relativeC31Full(j)), ...
        coherence,observedRatio,fourthOrderRatio, ...
        observedRatio/fourthOrderRatio, ...
        'VariableNames',{'AkpLow','AkpHigh','AkpMid', ...
        'eta2LocalSlope','c31ResidualLocalSlope', ...
        'relativeC31LocalSlope','complexSpectralCoherence', ...
        'observedResidualRatio','fourthOrderExpectedRatio', ...
        'observedToFourthOrderRatio'});
end
pairwise = vertcat(pairRows{:});
writetable(pairwise,fullfile(outputDir,'c31_eta22_dense_local_slopes.csv'));

fig = figure('Color','w','Position',[60 50 1500 720]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;
loglog(metrics.Akp,metrics.eta2RmsFull,'o-', ...
    'Color',[0.05 0.25 0.80],'LineWidth',1.5,'MarkerSize',6); hold on;
loglog(metrics.Akp,metrics.rawResidualRmsFull,'d--', ...
    'Color',[0.35 0.35 0.35],'LineWidth',1.3,'MarkerSize',6);
loglog(metrics.Akp,metrics.c31ResidualRmsFull,'s-', ...
    'Color',[0.82 0.12 0.12],'LineWidth',1.5,'MarkerSize',6);
grid on; box on; xlabel('Ak_p'); ylabel('full-domain RMS (m)');
title('Dense steepness scaling at linear focus');
legend('OW3D phase-2','raw-primary residual','C31 residual', ...
    'Location','northwest');
nexttile;
plot(pairwise.AkpMid,pairwise.c31ResidualLocalSlope,'s-', ...
    'Color',[0.82 0.12 0.12],'LineWidth',1.5,'MarkerSize',7); hold on;
yline(4,'--','O(\epsilon^4)','Color',[0.1 0.1 0.1],'LineWidth',1.2);
plot(pairwise.AkpMid,pairwise.eta2LocalSlope,'o-', ...
    'Color',[0.05 0.25 0.80],'LineWidth',1.3,'MarkerSize',6);
grid on; box on; xlabel('interval midpoint Ak_p');
ylabel('adjacent-point log-log slope'); ylim([0,9]);
title('Local apparent order');
legend('C31 residual','fourth-order reference','OW3D phase-2', ...
    'Location','best');
exportgraphics(fig,fullfile(outputDir, ...
    'c31_eta22_dense_scaling_and_local_order.png'),'Resolution',220);
close(fig);

fig = figure('Color','w','Position',[80 70 1420 650]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;
plot(metrics.Akp,100*metrics.relativeC31Full,'o-', ...
    'Color',[0.82 0.12 0.12],'LineWidth',1.5,'MarkerSize',7); hold on;
plot(metrics.Akp,100*metrics.relativeC31Peak,'s--', ...
    'Color',[0.90 0.47 0.05],'LineWidth',1.4,'MarkerSize',7);
grid on; box on; xlabel('Ak_p'); ylabel('residual / OW3D eta2 (%)');
legend('full domain','within one wavelength of focus','Location','northwest');
title('Remaining eta22 residual');
nexttile;
plot(metrics.Akp,metrics.relativeC31OverAkpSquaredFull,'o-', ...
    'Color',[0.05 0.25 0.80],'LineWidth',1.5,'MarkerSize',7); hold on;
plot(metrics.Akp,metrics.relativeC31OverAkpSquaredPeak,'s--', ...
    'Color',[0.55 0.20 0.72],'LineWidth',1.4,'MarkerSize',7);
grid on; box on; xlabel('Ak_p');
ylabel('(residual/eta2)/(Ak_p)^2');
legend('full domain','focus region','Location','northwest');
title('Fourth-order normalization (constant if eta2 is O(2))');
exportgraphics(fig,fullfile(outputDir, ...
    'c31_eta22_dense_relative_and_normalized.png'),'Resolution',220);
close(fig);

disp(metrics);
disp(rangeSlopes);
disp(pairwise);
fprintf('Outputs: %s\n',outputDir);

function slope = loglog_slope(x,y)
p = polyfit(log(x),log(y),1);
slope = p(1);
end

function slope = local_slope(x1,x2,y1,y2)
slope = log(y2/y1)/log(x2/x1);
end
