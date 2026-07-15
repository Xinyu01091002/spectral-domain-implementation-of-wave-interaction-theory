% Audit the full positive native-bin range reachable by C31 from the fixed
% initialized primary support. OW3D eta1 outside the input band is never used
% to fit c; it is an independent external test of the expanded target map.

close all;
here = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(fileparts(here));
run(fullfile(matlabDirectory,'setup_paths.m'));

cfg = struct();
cfg.g = 9.81;
cfg.h = 179.2115;
cfg.kp = 0.02790;
cfg.designFocusX = 11530.433252;
cfg.outputDir = fullfile(here,'outputs','smoke_alpha8_akp015_kd5_step01200');
cfg.sameSupportPlanPath = fullfile(here,'outputs', ...
    'smoke_alpha8_akp010_kd5_step01200','c31_kernel_plan_n150_kd5.mat');
cfg.reachablePlanPath = fullfile(cfg.outputDir, ...
    'c31_reachable_targets_input150_kd5.mat');
cfg.inverseTolerance = 1e-11;
cfg.inverseMaxIterations = 50;

diaryPath = fullfile(cfg.outputDir,'c31_reachable_target_audit.log');
if isfile(diaryPath), delete(diaryPath); end
diary(diaryPath);
cleanupDiary = onCleanup(@() diary('off'));

spectrum = readtable(fullfile(cfg.outputDir,'sector_spectra.csv'));
summary = readtable(fullfile(cfg.outputDir,'phase_gate_summary.csv'));
sameLoaded = load(cfg.sameSupportPlanPath,'plan');
samePlan = sameLoaded.plan;
Nfft = summary.fftNx(1);
dk = summary.dk(1);
kPositive = spectrum.k;
eta1Amplitude = 2.*complex(spectrum.eta1Real,spectrum.eta1Imag);
phi1Amplitude = 2.*complex(spectrum.phi1Real,spectrum.phi1Imag);
inputMask = logical(spectrum.inPrimarySupport) & spectrum.k>0;
inputIndices = find(inputMask);
inputK = spectrum.k(inputIndices);
yInside = eta1Amplitude(inputIndices);
assert(numel(inputK)==samePlan.N && max(abs(inputK-samePlan.k))<1e-14, ...
    'reachable_audit:inputPlan','Cached input plan does not match the case.');

[c,inverseTrace] = invert_same_support(samePlan,yInside, ...
    cfg.inverseTolerance,cfg.inverseMaxIterations);
writetable(inverseTrace,fullfile(cfg.outputDir, ...
    'c31_reachable_audit_inside_inverse_trace.csv'));
[c31Inside,~] = ow3d_apply_c31_kernel_plan_fd_density_1d(samePlan,c);

inputModes = round(inputK./dk);
maxReachMode = 2*inputModes(end)-inputModes(1);
allTargetModes = (1:maxReachMode).';
outsideModes = allTargetModes(~ismember(allTargetModes,inputModes));
outsideK = outsideModes.*dk;
if isfile(cfg.reachablePlanPath)
    loaded = load(cfg.reachablePlanPath,'reachablePlan');
    reachablePlan = loaded.reachablePlan;
    valid = reachablePlan.version==1 && ...
        max(abs(reachablePlan.inputK-inputK))<1e-14 && ...
        isequal(reachablePlan.targetModes,outsideModes) && ...
        reachablePlan.g==cfg.g && reachablePlan.h==cfg.h;
    assert(valid,'reachable_audit:stalePlan', ...
        'Cached reachable target plan does not match the case.');
    fprintf('Loaded reachable target plan: %s\n',cfg.reachablePlanPath);
else
    supportBounds = [summary.supportLowerBound(1),summary.supportUpperBound(1)];
    reachablePlan = ow3d_build_c31_reachable_target_plan_fd_density_1d( ...
        inputK,supportBounds,outsideK,cfg.g,cfg.h,cfg.kp);
    save(cfg.reachablePlanPath,'reachablePlan','-v7.3');
    fprintf('Saved reachable target plan: %s\n',cfg.reachablePlanPath);
end

contractionClock = tic;
c31Outside = ow3d_apply_c31_reachable_target_plan_fd_density_1d( ...
    reachablePlan,c);
contractionSeconds = toc(contractionClock);

targetK = allTargetModes.*dk;
observedY = eta1Amplitude(allTargetModes+1);
observedPhi = phi1Amplitude(allTargetModes+1);
cPadded = complex(zeros(maxReachMode,1));
cPadded(inputModes) = c;
observedCorrection = observedY-cPadded;
predictedC31 = complex(zeros(maxReachMode,1));
predictedC31(inputModes) = c31Inside;
predictedC31(outsideModes) = c31Outside;
insideTarget = ismember(allTargetModes,inputModes);
lowerTarget = allTargetModes<inputModes(1);
upperTarget = allTargetModes>inputModes(end);
outsideTarget = ~insideTarget;

metrics = [metric_row("inside_support_by_construction",insideTarget, ...
    predictedC31,observedCorrection); ...
    metric_row("outside_support_all_reachable",outsideTarget, ...
    predictedC31,observedCorrection); ...
    metric_row("outside_support_lower_side",lowerTarget, ...
    predictedC31,observedCorrection); ...
    metric_row("outside_support_upper_side",upperTarget, ...
    predictedC31,observedCorrection)];
writetable(metrics,fullfile(cfg.outputDir,'c31_reachable_target_metrics.csv'));

% Independent eta/phi linear-pair diagnostic. Select the propagation sign
% using only the initialized support, then report it unchanged outside.
omega = sqrt(cfg.g.*targetK.*tanh(targetK.*cfg.h));
phiCandidateMinus = -1i.*cfg.g./omega.*observedY;
phiCandidatePlus = 1i.*cfg.g./omega.*observedY;
minusResidual = norm(observedPhi(insideTarget)-phiCandidateMinus(insideTarget));
plusResidual = norm(observedPhi(insideTarget)-phiCandidatePlus(insideTarget));
if minusResidual<=plusResidual
    phiLinear = phiCandidateMinus;
    phiSign = -1;
else
    phiLinear = phiCandidatePlus;
    phiSign = 1;
end
phiPairResidual = abs(observedPhi-phiLinear)./max(abs(observedPhi),abs(phiLinear));
phiPairResidual(~isfinite(phiPairResidual)) = NaN;
phiMetrics = [phi_metric_row("inside_support",insideTarget,observedPhi,phiLinear); ...
    phi_metric_row("outside_support_all_reachable",outsideTarget,observedPhi,phiLinear); ...
    phi_metric_row("outside_support_upper_side",upperTarget,observedPhi,phiLinear)];
phiMetrics.propagationSign(:) = phiSign;
writetable(phiMetrics,fullfile(cfg.outputDir,'phase1_eta_phi_pair_metrics.csv'));

auditSpectrum = table(targetK,targetK./cfg.kp,insideTarget, ...
    real(observedY),imag(observedY),abs(observedY), ...
    real(cPadded),imag(cPadded),abs(cPadded), ...
    real(observedCorrection),imag(observedCorrection),abs(observedCorrection), ...
    real(predictedC31),imag(predictedC31),abs(predictedC31), ...
    abs(predictedC31-observedCorrection),phiPairResidual, ...
    'VariableNames', {'k','kOverKp','inInputSupport', ...
    'eta1ObservedReal','eta1ObservedImag','eta1ObservedAmplitude', ...
    'cPaddedReal','cPaddedImag','cPaddedAmplitude', ...
    'observedCorrectionReal','observedCorrectionImag', ...
    'observedCorrectionAmplitude','predictedC31Real','predictedC31Imag', ...
    'predictedC31Amplitude','c31ComplexResidualAmplitude', ...
    'etaPhiPointwiseRelativeResidual'});
writetable(auditSpectrum,fullfile(cfg.outputDir, ...
    'c31_reachable_target_spectra.csv'));

planSummary = table(numel(inputModes),maxReachMode,numel(outsideModes), ...
    inputK(1)/cfg.kp,inputK(end)/cfg.kp,targetK(end)/cfg.kp, ...
    reachablePlan.entryCount,reachablePlan.buildSeconds,contractionSeconds, ...
    'VariableNames', {'inputBinCount','positiveReachableTargetBinCount', ...
    'offSupportTargetBinCount','inputLowerKOverKp','inputUpperKOverKp', ...
    'maxReachableKOverKp','offSupportOrderedEntryCount', ...
    'planBuildSeconds','contractionSeconds'});
writetable(planSummary,fullfile(cfg.outputDir, ...
    'c31_reachable_target_plan_summary.csv'));

plot_reachable_spectra(targetK,observedCorrection,predictedC31, ...
    insideTarget,inputK,cfg);
plot_reachable_waveforms(targetK,observedCorrection,predictedC31,Nfft,dk,cfg);
plot_eta_phi_support(targetK,abs(observedY),phiPairResidual,insideTarget,inputK,cfg);

disp(planSummary);
disp(metrics);
disp(phiMetrics);
fprintf('Outputs: %s\n',cfg.outputDir);

function [c,trace] = invert_same_support(plan,y,tolerance,maxIterations)
c = y;
iteration = (0:maxIterations).';
residual = nan(maxIterations+1,1);
relativeUpdate = nan(maxIterations+1,1);
for step=0:maxIterations
    [c31,~] = ow3d_apply_c31_kernel_plan_fd_density_1d(plan,c);
    residual(step+1) = norm(c+c31-y)/max(norm(y),eps);
    if residual(step+1)<=tolerance
        trace = table(iteration(1:step+1),residual(1:step+1), ...
            relativeUpdate(1:step+1), ...
            'VariableNames',{'iteration','residual','relativeUpdate'});
        return;
    end
    candidate = y-c31;
    relativeUpdate(step+1) = norm(candidate-c)/max(norm(c),eps);
    c = candidate;
end
error('reachable_audit:inverseFailure','Same-support inverse did not converge.');
end

function row = metric_row(label,mask,prediction,observation)
p = prediction(mask); o = observation(mask);
optimalScale = real(p'*o)/max(real(p'*p),eps);
correlation = abs(p'*o)/max(norm(p)*norm(o),eps);
row = table(label,nnz(mask),norm(p-o)/max(norm(o),eps), ...
    norm(abs(p)-abs(o))/max(norm(abs(o)),eps),correlation,optimalScale, ...
    norm(p)/max(norm(o),eps), ...
    'VariableNames', {'region','binCount','complexRelativeL2', ...
    'amplitudeRelativeL2','complexCoherence','optimalScaleDiagnostic', ...
    'predictedToObservedNormRatio'});
end

function row = phi_metric_row(label,mask,measured,linearPrediction)
m = measured(mask); p = linearPrediction(mask);
row = table(label,nnz(mask),norm(m-p)/max(norm(m),eps), ...
    abs(m'*p)/max(norm(m)*norm(p),eps), ...
    real(p'*m)/max(real(p'*p),eps),NaN, ...
    'VariableNames', {'region','binCount','relativeL2','complexCoherence', ...
    'optimalScaleDiagnostic','propagationSign'});
end

function plot_reachable_spectra(k,observed,predicted,inside,inputK,cfg)
outside = ~inside;
peak = max(abs(observed));
fig = figure('Color','w','Position',[80 80 1450 850]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile;
semilogy(k/cfg.kp,abs(observed),'k','LineWidth',1.55); hold on;
semilogy(k/cfg.kp,abs(predicted),'--','Color',[0.82 0.12 0.12], ...
    'LineWidth',1.35);
xline(inputK(1)/cfg.kp,'k:','HandleVisibility','off');
xline(inputK(end)/cfg.kp,'k:','HandleVisibility','off');
grid on; box on; xlim([0 k(end)/cfg.kp]);
ylim([max(peak*1e-5,realmin),max([abs(observed);abs(predicted)])*2]);
ylabel('complex amplitude (m)');
title('Observed phase-1 correction proxy and finite-depth C31 on all reachable bins');
legend('OW3D eta1 - padded c','C31 from fixed 150-bin c','Location','best');
nexttile;
semilogy(k(outside)/cfg.kp,abs(predicted(outside)-observed(outside)), ...
    'Color',[0.05 0.25 0.80],'LineWidth',1.3); hold on;
semilogy(k(outside)/cfg.kp,abs(observed(outside)), ...
    'Color',[0.35 0.35 0.35],'LineWidth',1.0);
xline(inputK(1)/cfg.kp,'k:','HandleVisibility','off');
xline(inputK(end)/cfg.kp,'k:','HandleVisibility','off');
grid on; box on; xlim([0 k(end)/cfg.kp]);
ylim([max(peak*1e-5,realmin),peak*2]);
xlabel('k/k_p'); ylabel('complex amplitude (m)');
title('Off-support residual; no off-support OW3D data used in inverse');
legend('|C31-OW3D eta1|','|OW3D eta1|','Location','best');
exportgraphics(fig,fullfile(cfg.outputDir, ...
    'c31_reachable_target_spectra.png'),'Resolution',220);
close(fig);
end

function plot_reachable_waveforms(k,observed,predicted,Nfft,dk,cfg)
observedSpectrum = complex(zeros(Nfft,1));
predictedSpectrum = complex(zeros(Nfft,1));
modes = round(k./dk);
observedSpectrum(modes+1) = observed;
predictedSpectrum(modes+1) = predicted;
observedField = real(ifft(observedSpectrum)).*Nfft;
predictedField = real(ifft(predictedSpectrum)).*Nfft;
dx = 2*pi/(Nfft*dk);
x = (0:Nfft-1).'.*dx;
lambda = 2*pi/cfg.kp;
mask = abs(x-cfg.designFocusX)<=1.5*lambda;
xPlot = (x(mask)-cfg.designFocusX)./lambda;
fig = figure('Color','w','Position',[80 80 1450 760]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile;
plot(xPlot,observedField(mask),'k','LineWidth',1.55); hold on;
plot(xPlot,predictedField(mask),'--','Color',[0.82 0.12 0.12], ...
    'LineWidth',1.35);
grid on; box on; ylabel('phase-1 correction (m)');
title('Reachable-bin phase-1 correction waveform');
legend('OW3D eta1 - padded c','finite-depth C31','Location','best');
nexttile;
plot(xPlot,predictedField(mask)-observedField(mask), ...
    'Color',[0.05 0.25 0.80],'LineWidth',1.3);
grid on; box on; xlabel('(x-x_{focus})/\lambda_p');
ylabel('C31 - OW3D correction (m)'); title('Unfitted residual');
exportgraphics(fig,fullfile(cfg.outputDir, ...
    'c31_reachable_target_waveforms.png'),'Resolution',220);
close(fig);
end

function plot_eta_phi_support(k,etaAmplitude,pointResidual,inside,inputK,cfg)
fig = figure('Color','w','Position',[80 80 1450 700]);
yyaxis left;
semilogy(k/cfg.kp,etaAmplitude,'Color',[0.15 0.15 0.15], ...
    'LineWidth',1.15); ylabel('|eta_1| (m)');
yyaxis right;
plot(k/cfg.kp,pointResidual,'Color',[0.82 0.12 0.12], ...
    'LineWidth',1.0); ylabel('eta-phi linear-pair relative residual');
hold on;
plot(k(inside)/cfg.kp,pointResidual(inside),'.', ...
    'Color',[0.05 0.25 0.80],'MarkerSize',6);
xline(inputK(1)/cfg.kp,'k:','HandleVisibility','off');
xline(inputK(end)/cfg.kp,'k:','HandleVisibility','off');
grid on; box on; xlim([0 k(end)/cfg.kp]); ylim([0 2]);
xlabel('k/k_p');
title('Independent phase-1 eta/phi linear-pair diagnostic for input-support expansion');
legend('|eta_1|','all reachable bins','current 150 input bins','Location','best');
exportgraphics(fig,fullfile(cfg.outputDir, ...
    'phase1_eta_phi_input_support_diagnostic.png'),'Resolution',220);
close(fig);
end
