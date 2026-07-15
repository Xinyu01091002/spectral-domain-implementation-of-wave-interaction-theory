% Test whether the remaining OW3D phase-2 residual after C31 inversion is
% fourth-order-sized. This is an order/scale diagnostic, not an eta42
% identification: OW3D eta44 is used only as an independent fourth-order
% scale, never as a waveform surrogate for eta42.

close all;
here = fileparts(mfilename('fullpath'));
outputRoot = fullfile(here,'outputs');
outputDir = fullfile(outputRoot,'c31_residual_order_audit');
if ~isfolder(outputDir), mkdir(outputDir); end

akpValues = [0.12,0.15,0.18];
stepMatrix = [1200,1184;1200,1168;1200,1152];
timeNames = ["linear_focus","focus_envelope_max"];
kp = 0.02790;
lambda = 2*pi/kp;
eta44Band = [3.5,10];

rowCells = cell(numel(akpValues)*2,1);
residualSpectra = cell(numel(akpValues),2);
rowIndex = 0;
for caseIndex=1:numel(akpValues)
    for timeIndex=1:2
        rowIndex = rowIndex+1;
        step = stepMatrix(caseIndex,timeIndex);
        caseDir = sprintf('energy9999_alpha8_akp%03d_kd5_step%05d', ...
            round(100*akpValues(caseIndex)),step);
        casePath = fullfile(outputRoot,caseDir);
        waveforms = readtable(fullfile(casePath, ...
            'eta22_transform_comparison_waveforms.csv'));
        spectra = readtable(fullfile(casePath,'sector_spectra.csv'));
        summary = readtable(fullfile(casePath,'phase_gate_summary.csv'));

        N = summary.fftNx(1);
        x = waveforms.x_m;
        q = spectra.kOverKp;
        eta1Spectrum = complex(zeros(N,1));
        eta4Spectrum = complex(zeros(N,1));
        eta1Spectrum(1:height(spectra)) = 2*complex( ...
            spectra.eta1Real,spectra.eta1Imag);
        eta4Spectrum(1:height(spectra)) = 2*complex( ...
            spectra.eta4Real,spectra.eta4Imag);
        eta1Spectrum([1,N/2+1]) = 0;
        eta4Spectrum([1,N/2+1]) = 0;
        eta1 = reconstruct(eta1Spectrum);
        [~,peakIndex] = max(abs(hilbert(eta1)));
        peakX = x(peakIndex);
        focusMask = abs(x-peakX)<=lambda;

        eta44Mask = q>=eta44Band(1) & q<=eta44Band(2);
        eta44BandSpectrum = complex(zeros(N,1));
        eta44BandSpectrum(1:height(spectra)) = ...
            eta4Spectrum(1:height(spectra)).*eta44Mask;
        eta44 = reconstruct(eta44BandSpectrum);

        ow3d = waveforms.eta2_ow3d_cutoff5_m;
        rawResidual = ow3d-waveforms.eta22_raw_eta1_cutoff5_m;
        c31Residual = ow3d- ...
            waveforms.eta22_finite_depth_c31_inverse_cutoff5_m;
        c31ResidualSpectrum = 2*fft(c31Residual)/N;
        c31ResidualSpectrum(N/2+2:end) = 0;
        residualSpectra{caseIndex,timeIndex} = ...
            c31ResidualSpectrum(1:N/2+1);

        eta2RmsFull = rms(ow3d);
        rawResidualRmsFull = rms(rawResidual);
        c31ResidualRmsFull = rms(c31Residual);
        eta44RmsFull = rms(eta44);
        eta2RmsPeak = rms(ow3d(focusMask));
        rawResidualRmsPeak = rms(rawResidual(focusMask));
        c31ResidualRmsPeak = rms(c31Residual(focusMask));
        eta44RmsPeak = rms(eta44(focusMask));
        relativeC31Full = c31ResidualRmsFull/eta2RmsFull;
        relativeC31Peak = c31ResidualRmsPeak/eta2RmsPeak;

        rowCells{rowIndex} = table(akpValues(caseIndex),step, ...
            timeNames(timeIndex),peakX,eta2RmsFull,rawResidualRmsFull, ...
            c31ResidualRmsFull,eta44RmsFull,eta2RmsPeak, ...
            rawResidualRmsPeak,c31ResidualRmsPeak,eta44RmsPeak, ...
            relativeC31Full,relativeC31Peak, ...
            relativeC31Full/akpValues(caseIndex)^2, ...
            relativeC31Peak/akpValues(caseIndex)^2, ...
            c31ResidualRmsFull/max(eta44RmsFull,eps), ...
            c31ResidualRmsPeak/max(eta44RmsPeak,eps), ...
            'VariableNames', {'Akp','step','timeDefinition','eta1PeakX', ...
            'eta2RmsFull','rawResidualRmsFull','c31ResidualRmsFull', ...
            'eta44RmsFull','eta2RmsPeak','rawResidualRmsPeak', ...
            'c31ResidualRmsPeak','eta44RmsPeak','relativeC31Full', ...
            'relativeC31Peak','relativeC31OverAkpSquaredFull', ...
            'relativeC31OverAkpSquaredPeak', ...
            'c31ResidualOverEta44Full','c31ResidualOverEta44Peak'});
    end
end
rows = vertcat(rowCells{:});
writetable(rows,fullfile(outputDir,'c31_eta22_residual_order_metrics.csv'));

slopeCells = cell(2,1);
coherenceCells = cell(2*3,1);
coherenceIndex = 0;
for timeIndex=1:2
    selected = rows(rows.timeDefinition==timeNames(timeIndex),:);
    slopeCells{timeIndex} = table(timeNames(timeIndex), ...
        loglog_slope(selected.Akp,selected.eta2RmsFull), ...
        loglog_slope(selected.Akp,selected.rawResidualRmsFull), ...
        loglog_slope(selected.Akp,selected.c31ResidualRmsFull), ...
        loglog_slope(selected.Akp,selected.eta44RmsFull), ...
        loglog_slope(selected.Akp,selected.relativeC31Full), ...
        loglog_slope(selected.Akp,selected.eta2RmsPeak), ...
        loglog_slope(selected.Akp,selected.c31ResidualRmsPeak), ...
        loglog_slope(selected.Akp,selected.eta44RmsPeak), ...
        'VariableNames', {'timeDefinition','eta2FullSlope', ...
        'rawResidualFullSlope','c31ResidualFullSlope','eta44FullSlope', ...
        'relativeC31FullSlope','eta2PeakSlope','c31ResidualPeakSlope', ...
        'eta44PeakSlope'});
    pairs = [1,2;2,3;1,3];
    for pairIndex=1:size(pairs,1)
        coherenceIndex = coherenceIndex+1;
        i = pairs(pairIndex,1); j = pairs(pairIndex,2);
        r1 = residualSpectra{i,timeIndex};
        r2 = residualSpectra{j,timeIndex};
        mask = ((0:numel(r1)-1).'*summary.dk(1)/kp)<=5;
        r1 = r1(mask); r2 = r2(mask);
        coherence = abs(r1'*r2)/max(norm(r1)*norm(r2),eps);
        observedRatio = norm(r2)/max(norm(r1),eps);
        fourthOrderRatio = (akpValues(j)/akpValues(i))^4;
        coherenceCells{coherenceIndex} = table(timeNames(timeIndex), ...
            akpValues(i),akpValues(j),coherence,observedRatio, ...
            fourthOrderRatio,observedRatio/fourthOrderRatio, ...
            'VariableNames', {'timeDefinition','AkpLow','AkpHigh', ...
            'complexSpectralCoherence','observedResidualNormRatio', ...
            'fourthOrderExpectedRatio','observedToFourthOrderRatio'});
    end
end
slopes = vertcat(slopeCells{:});
coherence = vertcat(coherenceCells{:});
writetable(slopes,fullfile(outputDir,'c31_eta22_residual_order_slopes.csv'));
writetable(coherence,fullfile(outputDir, ...
    'c31_eta22_residual_spectral_coherence.csv'));

fig = figure('Color','w','Position',[70 60 1450 680]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for timeIndex=1:2
    selected = rows(rows.timeDefinition==timeNames(timeIndex),:);
    nexttile;
    loglog(selected.Akp,selected.eta2RmsFull,'o-', ...
        'Color',[0.05 0.25 0.80],'LineWidth',1.4,'MarkerSize',7); hold on;
    loglog(selected.Akp,selected.c31ResidualRmsFull,'s--', ...
        'Color',[0.82 0.12 0.12],'LineWidth',1.4,'MarkerSize',7);
    loglog(selected.Akp,selected.eta44RmsFull,'^-.', ...
        'Color',[0.90 0.47 0.05],'LineWidth',1.4,'MarkerSize',7);
    grid on; box on; xlabel('Ak_p'); ylabel('full-domain RMS (m)');
    title(sprintf('%s: slopes eta2 %.2f, residual %.2f, eta4 scale %.2f', ...
        strrep(timeNames(timeIndex),'_',' '), ...
        slopes.eta2FullSlope(timeIndex), ...
        slopes.c31ResidualFullSlope(timeIndex), ...
        slopes.eta44FullSlope(timeIndex)));
    legend('OW3D phase-2','C31-corrected residual', ...
        'OW3D phase-4, 3.5<=k/k_p<=10','Location','best');
end
exportgraphics(fig,fullfile(outputDir, ...
    'c31_eta22_residual_order_scaling.png'),'Resolution',220);
close(fig);

fig = figure('Color','w','Position',[80 80 1400 650]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for timeIndex=1:2
    selected = rows(rows.timeDefinition==timeNames(timeIndex),:);
    nexttile;
    plot(selected.Akp,selected.relativeC31Full,'o-', ...
        'Color',[0.82 0.12 0.12],'LineWidth',1.4,'MarkerSize',7); hold on;
    plot(selected.Akp,selected.relativeC31OverAkpSquaredFull,'s--', ...
        'Color',[0.05 0.25 0.80],'LineWidth',1.4,'MarkerSize',7);
    plot(selected.Akp,selected.c31ResidualOverEta44Full,'^-.', ...
        'Color',[0.90 0.47 0.05],'LineWidth',1.4,'MarkerSize',7);
    grid on; box on; xlabel('Ak_p');
    title(strrep(timeNames(timeIndex),'_',' '));
    legend('residual/eta2','(residual/eta2)/(Ak_p)^2', ...
        'residual/phase-4 scale','Location','best');
end
exportgraphics(fig,fullfile(outputDir, ...
    'c31_eta22_residual_relative_order.png'),'Resolution',220);
close(fig);

disp(rows);
disp(slopes);
disp(coherence);
fprintf('Outputs: %s\n',outputDir);

function y = reconstruct(spectrum)
y = real(ifft(spectrum))*numel(spectrum);
end

function slope = loglog_slope(x,y)
p = polyfit(log(x),log(y),1);
slope = p(1);
end
