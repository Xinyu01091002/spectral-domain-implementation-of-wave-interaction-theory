function audit_ow3d_eta_phi_task1_narrowband
%AUDIT_OW3D_ETA_PHI_TASK1_NARROWBAND Persist the pre-inverse pair gate.
%   Uses only OW3D phase one.  It compares finite-depth-linear and strict
%   deep-water potential normalizations on a fixed common band, then tests
%   the Task-1 narrow-band cubic pair difference without fitting it.

scriptDir = fileparts(mfilename('fullpath'));
outputRoot = fullfile(scriptDir,'outputs');
auditDir = fullfile(outputRoot,'deepwater_eta_phi_pair_gate');
if ~isfolder(auditDir)
    mkdir(auditDir);
end

g = 9.81;
akpList = [0.10;0.12;0.15;0.18];
fixedBand = [0.5,1.5];
nCase = numel(akpList);
inputBinCount = zeros(nCase,1);
fixedBandBinCount = zeros(nCase,1);
propagationSign = zeros(nCase,1);
pairFdRelativeL2 = zeros(nCase,1);
pairDwRelativeL2 = zeros(nCase,1);
pairFdCoherence = zeros(nCase,1);
pairFdOptimalScale = complex(zeros(nCase,1));
observedDifferenceRelativeL2 = zeros(nCase,1);
task1DifferenceRelativeL2 = zeros(nCase,1);
task1DifferenceCoherence = zeros(nCase,1);
task1OptimalScale = complex(zeros(nCase,1));
task1ScaledResidual = zeros(nCase,1);

representative = struct;
for q = 1:nCase
    akp = akpList(q);
    caseDir = fullfile(outputRoot,sprintf( ...
        'energy9999_alpha8_akp%03d_kd5_step01200',round(100*akp)));
    spectrum = readtable(fullfile(caseDir,'sector_spectra.csv'));
    summary = readtable(fullfile(caseDir,'phase_gate_summary.csv'));
    N = summary.fftNx(1);
    kp = summary.kp(1);
    h = summary.h(1);
    eta = 2.*complex(spectrum.eta1Real,spectrum.eta1Imag);
    phiS = 2.*complex(spectrum.phi1Real,spectrum.phi1Imag);
    k = spectrum.k;
    kOverKp = k./kp;
    omegaFd = sqrt(g.*k.*tanh(k.*h));
    omegaDw = sqrt(g.*k);
    input = logical(spectrum.inPrimarySupport) & k > 0;
    band = kOverKp >= fixedBand(1) & kOverKp <= fixedBand(2);
    inputBinCount(q) = nnz(input);
    fixedBandBinCount(q) = nnz(band);

    positiveK = k > 0;
    phiMinus = complex(zeros(size(phiS)));
    phiPlus = complex(zeros(size(phiS)));
    phiMinus(positiveK) = -1i.*g./omegaFd(positiveK).*eta(positiveK);
    phiPlus(positiveK) = 1i.*g./omegaFd(positiveK).*eta(positiveK);
    if norm(phiS(input)-phiMinus(input)) <= ...
            norm(phiS(input)-phiPlus(input))
        propagationSign(q) = -1;
    else
        propagationSign(q) = 1;
    end
    assert(propagationSign(q) == -1, ...
        'ow3d_pair_audit:propagationSign', ...
        'The approved OW3D propagation sign changed for Akp=%.2f.',akp);

    zPhiFd = complex(zeros(size(phiS)));
    zPhiDw = complex(zeros(size(phiS)));
    zPhiFd(positiveK) = 1i.*omegaFd(positiveK)./g.*phiS(positiveK);
    zPhiDw(positiveK) = 1i.*omegaDw(positiveK)./g.*phiS(positiveK);
    differenceObserved = zPhiFd-eta;
    pairFdRelativeL2(q) = norm(differenceObserved(band))./norm(eta(band));
    pairDwRelativeL2(q) = norm(zPhiDw(band)-eta(band))./norm(eta(band));
    pairFdCoherence(q) = complex_coherence(zPhiFd(band),eta(band));
    pairFdOptimalScale(q) = ...
        (zPhiFd(band)'*eta(band))./(zPhiFd(band)'*zPhiFd(band));

    analyticSpectrum = complex(zeros(N,1));
    inputIndex = find(input);
    analyticSpectrum(inputIndex) = eta(inputIndex);
    analyticEta = ifft(analyticSpectrum).*N;
    task1DifferenceX = -0.25.*kp.^2.*abs(analyticEta).^2.*analyticEta;
    task1RawSpectrum = fft(task1DifferenceX)./N;
    task1Difference = fold_real_positive_amplitude(task1RawSpectrum);
    task1Difference = task1Difference(1:height(spectrum));
    observedDifferenceRelativeL2(q) = ...
        norm(differenceObserved(band))./norm(eta(band));
    task1DifferenceRelativeL2(q) = ...
        norm(task1Difference(band))./norm(eta(band));
    task1DifferenceCoherence(q) = ...
        complex_coherence(task1Difference(band),differenceObserved(band));
    task1OptimalScale(q) = (task1Difference(band)'* ...
        differenceObserved(band))./(task1Difference(band)'* ...
        task1Difference(band));
    task1ScaledResidual(q) = norm(differenceObserved(band)- ...
        task1OptimalScale(q).*task1Difference(band))./...
        norm(differenceObserved(band));

    if abs(akp-0.15) < 1e-12
        representative = build_representative(summary,spectrum,eta,zPhiFd, ...
            differenceObserved,task1Difference,band,kOverKp);
    end
end

metrics = table(akpList,inputBinCount,fixedBandBinCount,propagationSign, ...
    pairFdRelativeL2,pairDwRelativeL2,pairFdCoherence, ...
    real(pairFdOptimalScale),imag(pairFdOptimalScale), ...
    observedDifferenceRelativeL2,task1DifferenceRelativeL2, ...
    task1DifferenceCoherence,real(task1OptimalScale), ...
    imag(task1OptimalScale),task1ScaledResidual, ...
    'VariableNames', {'Akp','inputBinCount','fixedBandBinCount', ...
    'propagationSign','pairFdRelativeL2','pairDwRelativeL2', ...
    'pairFdCoherence','pairFdOptimalScaleReal','pairFdOptimalScaleImag', ...
    'observedDifferenceRelativeL2','task1DifferenceRelativeL2', ...
    'task1DifferenceCoherence','task1OptimalScaleReal', ...
    'task1OptimalScaleImag','task1ScaledResidual'});
writetable(metrics,fullfile(auditDir,'eta_phi_task1_pair_metrics.csv'));
writetable(representative.spectra, ...
    fullfile(auditDir,'akp015_pair_spectra.csv'));
writetable(representative.waveforms, ...
    fullfile(auditDir,'akp015_pair_waveforms.csv'));
plot_summary(metrics,fixedBand,auditDir);
plot_representative(representative,fixedBand,auditDir);

fprintf('OW3D eta/phiS Task-1 pre-inverse gate\n');
disp(metrics(:,{'Akp','pairFdRelativeL2','pairDwRelativeL2', ...
    'task1DifferenceRelativeL2','task1DifferenceCoherence', ...
    'task1ScaledResidual'}));
end

function amplitude = fold_real_positive_amplitude(rawSpectrum)
N = numel(rawSpectrum);
assert(mod(N,2) == 0, ...
    'ow3d_pair_audit:grid', 'Expected an even FFT size.');
amplitude = complex(zeros(N/2+1,1));
amplitude(1) = 2.*real(rawSpectrum(1));
for mode = 1:(N/2-1)
    amplitude(mode+1) = rawSpectrum(mode+1)+ ...
        conj(rawSpectrum(N-mode+1));
end
amplitude(end) = 2.*real(rawSpectrum(N/2+1));
end

function value = complex_coherence(a,b)
value = abs(a'*b)./max(norm(a).*norm(b),eps);
end

function out = build_representative(summary,spectrum,eta,zPhi, ...
    observedDifference,task1Difference,band,kOverKp)
N = summary.fftNx(1);
dx = summary.dx(1);
kp = summary.kp(1);
etaBand = reconstruct_band(eta,band,N);
zPhiBand = reconstruct_band(zPhi,band,N);
observedBand = reconstruct_band(observedDifference,band,N);
task1Band = reconstruct_band(task1Difference,band,N);
[~,focusIndex] = max(abs(hilbert(etaBand)));
periodicIndex = mod((0:N-1).'-focusIndex+floor(N/2),N)+1;
xRelative = ((0:N-1).'-floor(N/2)).*dx;
out.waveforms = table(xRelative,etaBand(periodicIndex), ...
    zPhiBand(periodicIndex),observedBand(periodicIndex), ...
    task1Band(periodicIndex), ...
    'VariableNames', {'xRelative','eta1Band','phi1NormalizedBand', ...
    'observedPairDifferenceBand','task1PairDifferenceBand'});
out.spectra = table(spectrum.k,kOverKp,band,abs(eta),abs(zPhi), ...
    abs(observedDifference),abs(task1Difference), ...
    'VariableNames', {'k','kOverKp','inFixedBand','eta1Amplitude', ...
    'phi1NormalizedAmplitude','observedPairDifferenceAmplitude', ...
    'task1PairDifferenceAmplitude'});
out.kp = kp;
end

function field = reconstruct_band(amplitude,band,N)
spectrum = complex(zeros(N,1));
indices = find(band);
spectrum(indices) = amplitude(indices);
field = real(ifft(spectrum)).*N;
end

function plot_summary(metrics,fixedBand,auditDir)
fig = figure('Color','w','Position',[80,80,1080,760]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
nexttile;
plot(metrics.Akp,100.*metrics.pairFdRelativeL2,'o-', ...
    'LineWidth',1.3); hold on;
plot(metrics.Akp,100.*metrics.pairDwRelativeL2,'s--', ...
    'LineWidth',1.2); grid on; box on;
xlabel('Ak_p'); ylabel('relative L_2 (%)');
title(sprintf('Raw phase-1 pair mismatch, %.1f <= k/k_p <= %.1f', ...
    fixedBand(1),fixedBand(2)));
legend({'finite-depth linear normalization','strict deep-water normalization'}, ...
    'Location','northwest');
nexttile;
plot(metrics.Akp,100.*metrics.observedDifferenceRelativeL2,'o-', ...
    'LineWidth',1.3); hold on;
plot(metrics.Akp,100.*metrics.task1DifferenceRelativeL2,'s--', ...
    'LineWidth',1.2); grid on; box on;
xlabel('Ak_p'); ylabel('relative to ||eta_1|| (%)');
title('Observed versus Task-1 narrow-band pair difference');
legend({'observed z_{phi}-eta','Task-1 prediction'},'Location','northwest');
nexttile;
plot(metrics.Akp,metrics.task1DifferenceCoherence,'o-', ...
    'LineWidth',1.3); grid on; box on; ylim([0,1]);
xlabel('Ak_p'); ylabel('complex coherence');
title('Task-1 prediction versus observed pair difference');
nexttile;
plot(metrics.Akp,metrics.task1ScaledResidual,'o-', ...
    'LineWidth',1.3); grid on; box on; ylim([0,1]);
xlabel('Ak_p'); ylabel('residual after diagnostic scale');
title('Scale is diagnostic only; never used by inverse');
exportgraphics(fig,fullfile(auditDir,'eta_phi_task1_pair_summary.png'), ...
    'Resolution',220);
close(fig);
end

function plot_representative(data,fixedBand,auditDir)
lambdaP = 2*pi/data.kp;
window = abs(data.waveforms.xRelative) <= 3.*lambdaP;
fig = figure('Color','w','Position',[60,80,1180,760]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
nexttile;
plot(data.waveforms.xRelative(window)./lambdaP, ...
    data.waveforms.eta1Band(window),'LineWidth',1.2); hold on;
plot(data.waveforms.xRelative(window)./lambdaP, ...
    data.waveforms.phi1NormalizedBand(window),'--','LineWidth',1.2);
grid on; box on; xlabel('(x-x_f)/lambda_p'); ylabel('eta units (m)');
title('Ak_p=0.15 fixed-band phase-1 pair');
legend({'eta_1','i omega phi_1^S/g'},'Location','best');
nexttile;
plot(data.waveforms.xRelative(window)./lambdaP, ...
    data.waveforms.observedPairDifferenceBand(window),'LineWidth',1.2); hold on;
plot(data.waveforms.xRelative(window)./lambdaP, ...
    data.waveforms.task1PairDifferenceBand(window),'--','LineWidth',1.2);
grid on; box on; xlabel('(x-x_f)/lambda_p'); ylabel('difference (m)');
title('Pair-difference waveform; no scale fitting');
legend({'observed','Task-1 narrow-band'},'Location','best');
nexttile([1,2]);
positive = data.spectra.kOverKp > 0 & data.spectra.kOverKp <= 4;
semilogy(data.spectra.kOverKp(positive), ...
    data.spectra.eta1Amplitude(positive),'LineWidth',1.15); hold on;
semilogy(data.spectra.kOverKp(positive), ...
    data.spectra.phi1NormalizedAmplitude(positive),'--','LineWidth',1.15);
semilogy(data.spectra.kOverKp(positive), ...
    data.spectra.observedPairDifferenceAmplitude(positive),'LineWidth',1.0);
semilogy(data.spectra.kOverKp(positive), ...
    data.spectra.task1PairDifferenceAmplitude(positive),'--','LineWidth',1.0);
maximum = max(data.spectra.eta1Amplitude(positive));
ylim([max(maximum.*1e-7,1e-12),maximum.*2]);
xline(fixedBand(1),'k:','HandleVisibility','off');
xline(fixedBand(2),'k:','HandleVisibility','off');
grid on; box on; xlim([0,4]); xlabel('k/k_p'); ylabel('one-sided amplitude (m)');
title('Full unfiltered diagnostic spectrum; dotted lines mark comparison band');
legend({'eta_1','i omega phi_1^S/g','observed difference', ...
    'Task-1 narrow-band difference'},'Location','southwest');
exportgraphics(fig,fullfile(auditDir,'akp015_eta_phi_task1_waveform_spectrum.png'), ...
    'Resolution',220);
close(fig);
end
