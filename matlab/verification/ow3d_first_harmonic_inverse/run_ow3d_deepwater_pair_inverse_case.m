function run_ow3d_deepwater_pair_inverse_case(akp)
%RUN_OW3D_DEEPWATER_PAIR_INVERSE_CASE Phase-one surface-pair inverse gate.
%   Uses the actual finite-depth linear dispersion to normalize OW3D phiS
%   into eta units, while retaining the complete deep-water cubic ordered
%   eta/phiS kernels.  This explicit hybrid isolates the cubic coordinate
%   hypothesis without mislabelling low-k linear finite-depth dispersion as
%   a nonlinear pair correction.

if nargin < 1
    akp = 0.10;
end
assert(isscalar(akp) && isfinite(akp) && akp > 0, ...
    'ow3d_pair_case:akp', 'akp must be a finite positive scalar.');

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(fileparts(scriptDir));
run(fullfile(matlabDir,'setup_paths.m'));
addpath(scriptDir);
sourceDir = fullfile(scriptDir,'outputs',sprintf( ...
    'energy9999_alpha8_akp%03d_kd5_step01200',round(100.*akp)));
assert(isfolder(sourceDir), ...
    'ow3d_pair_case:missingSource', ...
    'Run the approved energy9999 case first: %s',sourceDir);
outputDir = fullfile(scriptDir,'outputs',sprintf( ...
    'deepwater_pair_inverse_alpha8_akp%03d_kd5_step01200', ...
    round(100.*akp)));
if ~isfolder(outputDir)
    mkdir(outputDir);
end

spectrum = readtable(fullfile(sourceDir,'sector_spectra.csv'));
summary = readtable(fullfile(sourceDir,'phase_gate_summary.csv'));
g = 9.81;
Nfft = summary.fftNx(1);
dk = summary.dk(1);
kp = summary.kp(1);
h = summary.h(1);
input = logical(spectrum.inPrimarySupport) & spectrum.k > 0;
inputIndex = find(input);
primaryK = spectrum.k(inputIndex);
primaryMode = round(primaryK./dk);
yEta = 2.*complex(spectrum.eta1Real(inputIndex), ...
    spectrum.eta1Imag(inputIndex));
yPhiS = 2.*complex(spectrum.phi1Real(inputIndex), ...
    spectrum.phi1Imag(inputIndex));
omegaFd = sqrt(g.*primaryK.*tanh(primaryK.*h));

buildClock = tic;
plan = ow3d_build_deepwater_pair_kernel_plan_1d( ...
    primaryK,dk,g,primaryMode);
planBuildSeconds = toc(buildClock);
cfg = struct('omega',omegaFd,'propagationSign',-1, ...
    'jointWeights',[0.5,0.5],'tolerance',1e-10, ...
    'maxIterations',100,'damping',1);
inverse = ow3d_inverse_deepwater_surface_pair_1d( ...
    yEta,yPhiS,plan,cfg);

method = ["raw_eta_primary";"eta_only_inverse"; ...
    "phiS_only_inverse";"joint_equal_weight_inverse"];
cList = {yEta;inverse.etaOnly.c;inverse.phiOnly.c;inverse.joint.c};
metricRows = cell(4,1);
spectra = table(primaryK,primaryK./kp,real(yEta),imag(yEta), ...
    abs(yEta),real(inverse.yPhiNormalized),imag(inverse.yPhiNormalized), ...
    abs(inverse.yPhiNormalized), ...
    'VariableNames', {'k','kOverKp','yEtaReal','yEtaImag','yEtaAmplitude', ...
    'yPhiNormalizedReal','yPhiNormalizedImag','yPhiNormalizedAmplitude'});
for q = 1:4
    evaluated = evaluate_primary(cList{q},plan,omegaFd,g,yEta, ...
        inverse.yPhiNormalized);
    metricRows{q} = table(method(q), ...
        norm(cList{q}-yEta)./norm(yEta), ...
        norm(cList{q}-inverse.yPhiNormalized)./...
            norm(inverse.yPhiNormalized), ...
        evaluated.etaResidual,evaluated.phiResidual, ...
        evaluated.pairResidual,evaluated.modelPairDifferenceRelativeToEta, ...
        evaluated.modelPairDifferenceCoherence, ...
        evaluated.unfittedPairDifferenceResidual, ...
        iteration_count(q,inverse), ...
        'VariableNames', {'method','cRelativeToRawEta', ...
        'cRelativeToRawPhiNormalized','etaClosureResidual', ...
        'phiNormalizedClosureResidual','pairClosureResidual', ...
        'modelPairDifferenceRelativeToEta', ...
        'modelPairDifferenceCoherence', ...
        'unfittedPairDifferenceResidual','iterations'});
    prefix = char(matlab.lang.makeValidName(method(q)));
    spectra.([prefix,'CReal']) = real(cList{q});
    spectra.([prefix,'CImag']) = imag(cList{q});
    spectra.([prefix,'CAmplitude']) = abs(cList{q});
    spectra.([prefix,'EtaResidualAmplitude']) = abs(evaluated.etaDifference);
    spectra.([prefix,'PhiResidualAmplitude']) = abs(evaluated.phiDifference);
    spectra.([prefix,'ModelPairDifferenceAmplitude']) = ...
        abs(evaluated.modelPairDifference);
    spectra.([prefix,'PairModelErrorAmplitude']) = ...
        abs(evaluated.observedPairDifference-evaluated.modelPairDifference);
end
metrics = vertcat(metricRows{:});
metrics.kernelPlanBuildSeconds(:) = planBuildSeconds;
metrics.cachedTripleCount(:) = plan.retainedOrderedTripleCount;
metrics.allNonzeroTripleCount(:) = plan.referenceRetainedOrderedTripleCount;

planSummary = table(numel(primaryK),primaryK(1),primaryK(end), ...
    primaryK(1)./kp,primaryK(end)./kp,plan.orderedTripleCount, ...
    plan.referenceRetainedOrderedTripleCount,plan.retainedOrderedTripleCount, ...
    plan.omittedZeroCount,planBuildSeconds,string(plan.indexStorage), ...
    'VariableNames', {'primaryBinCount','primaryLowerK','primaryUpperK', ...
    'primaryLowerKOverKp','primaryUpperKOverKp','orderedTripleCount', ...
    'allNonzeroTripleCount','cachedPrimaryTargetTripleCount', ...
    'omittedZeroCount','kernelPlanBuildSeconds','indexStorage'});
writetable(metrics,fullfile(outputDir,'phase1_pair_inverse_metrics.csv'));
writetable(spectra,fullfile(outputDir,'phase1_pair_inverse_spectra.csv'));
writetable(planSummary,fullfile(outputDir,'phase1_pair_plan_summary.csv'));
writetable(inverse.etaOnly.trace,fullfile(outputDir,'eta_only_trace.csv'));
writetable(inverse.phiOnly.trace,fullfile(outputDir,'phi_only_trace.csv'));
writetable(inverse.joint.trace,fullfile(outputDir,'joint_trace.csv'));

waveforms = build_waveforms(cList,inverse.yPhiNormalized,inputIndex, ...
    Nfft,summary.dx(1),kp);
writetable(waveforms,fullfile(outputDir,'phase1_pair_inverse_waveforms.csv'));
plot_pair_inverse(metrics,spectra,waveforms,outputDir,akp);

logPath = fullfile(outputDir,'phase1_pair_inverse_run.log');
fid = fopen(logPath,'w');
assert(fid >= 0,'ow3d_pair_case:log','Could not write %s.',logPath);
cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'OW3D deep-water cubic pair inverse with FD linear normalization\n');
fprintf(fid,'Akp %.3f, kp*h %.8f, input bins %d\n', ...
    akp,kp.*h,numel(primaryK));
fprintf(fid,'plan build %.6f s; cached triples %d of %d nonzero\n', ...
    planBuildSeconds,plan.retainedOrderedTripleCount, ...
    plan.referenceRetainedOrderedTripleCount);
for q = 1:height(metrics)
    fprintf(fid,'%s eta %.9g phi %.9g pair %.9g iterations %d\n', ...
        metrics.method(q),metrics.etaClosureResidual(q), ...
        metrics.phiNormalizedClosureResidual(q), ...
        metrics.pairClosureResidual(q),metrics.iterations(q));
end
clear cleanup;

fprintf('OW3D phase-1 eta/phiS pair inverse gate, Akp=%.2f\n',akp);
disp(metrics);
fprintf('Output: %s\n',outputDir);
end

function count = iteration_count(index,inverse)
if index == 1
    count = 0;
elseif index == 2
    count = inverse.etaOnly.iterations;
elseif index == 3
    count = inverse.phiOnly.iterations;
else
    count = inverse.joint.iterations;
end
end

function out = evaluate_primary(c,plan,omega,g,yEta,yPhi)
cubic = ow3d_apply_deepwater_pair_kernel_plan_1d(plan,c);
target = double(plan.primaryMode);
etaMapped = c+cubic.eta3(target);
phiMapped = c+1i.*omega./g.*cubic.phiS3(target);
out.etaDifference = etaMapped-yEta;
out.phiDifference = phiMapped-yPhi;
out.etaResidual = norm(out.etaDifference)./norm(yEta);
out.phiResidual = norm(out.phiDifference)./norm(yPhi);
out.pairResidual = sqrt((norm(out.etaDifference).^2+ ...
    norm(out.phiDifference).^2)./(norm(yEta).^2+norm(yPhi).^2));
out.modelPairDifference = 1i.*omega./g.*cubic.phiS3(target)- ...
    cubic.eta3(target);
out.observedPairDifference = yPhi-yEta;
out.modelPairDifferenceRelativeToEta = ...
    norm(out.modelPairDifference)./norm(yEta);
out.modelPairDifferenceCoherence = abs(out.modelPairDifference'* ...
    out.observedPairDifference)./max(norm(out.modelPairDifference).* ...
    norm(out.observedPairDifference),eps);
out.unfittedPairDifferenceResidual = norm(out.observedPairDifference- ...
    out.modelPairDifference)./norm(out.observedPairDifference);
end

function tableOut = build_waveforms(cList,yPhi,inputIndex,N,dx,kp)
fields = zeros(N,5);
amplitudes = [{yPhi};cList];
for q = 1:5
    spectrum = complex(zeros(N,1));
    spectrum(inputIndex) = amplitudes{q};
    fields(:,q) = real(ifft(spectrum)).*N;
end
[~,focusIndex] = max(abs(hilbert(fields(:,2))));
periodicIndex = mod((0:N-1).'-focusIndex+floor(N/2),N)+1;
xRelative = ((0:N-1).'-floor(N/2)).*dx;
tableOut = table(xRelative,fields(periodicIndex,2),fields(periodicIndex,1), ...
    fields(periodicIndex,3),fields(periodicIndex,4),fields(periodicIndex,5), ...
    'VariableNames', {'xRelative','rawEta','rawPhiNormalized', ...
    'etaOnlyC','phiOnlyC','jointC'});
tableOut.xOverLambdaP = tableOut.xRelative./(2*pi/kp);
end

function plot_pair_inverse(metrics,spectra,waveforms,outputDir,akp)
fig = figure('Color','w','Position',[60,80,1220,780]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
nexttile;
window = abs(waveforms.xOverLambdaP) <= 3;
plot(waveforms.xOverLambdaP(window),waveforms.rawEta(window), ...
    'LineWidth',1.2); hold on;
plot(waveforms.xOverLambdaP(window),waveforms.rawPhiNormalized(window), ...
    '--','LineWidth',1.2);
plot(waveforms.xOverLambdaP(window),waveforms.jointC(window), ...
    ':','LineWidth',1.3);
grid on; box on; xlabel('(x-x_f)/lambda_p'); ylabel('eta units (m)');
title(sprintf('Ak_p=%.2f phase-1 pair and joint primary',akp));
legend({'raw eta_1','i omega_{FD} phi_1^S/g','joint c'},'Location','best');
nexttile;
bar(categorical(metrics.method),100.*[metrics.etaClosureResidual, ...
    metrics.phiNormalizedClosureResidual]);
grid on; box on; ylabel('closure relative L_2 (%)');
title('Inverse-definition closure only; no phase-2/3 data');
legend({'eta_1','normalized phi_1^S'},'Location','northwest');
nexttile([1,2]);
semilogy(spectra.kOverKp,spectra.yEtaAmplitude,'LineWidth',1.2); hold on;
semilogy(spectra.kOverKp,spectra.yPhiNormalizedAmplitude,'--', ...
    'LineWidth',1.2);
semilogy(spectra.kOverKp,spectra.joint_equal_weight_inverseCAmplitude, ...
    ':','LineWidth',1.3);
maximum = max(spectra.yEtaAmplitude);
ylim([max(maximum.*1e-7,1e-12),maximum.*2]);
xlim([max(0,min(spectra.kOverKp)-0.1),max(spectra.kOverKp)+0.1]);
grid on; box on; xlabel('k/k_p'); ylabel('one-sided amplitude (m)');
title('Native-bin primary spectra; no interpolation or fitted scale');
legend({'raw eta_1','i omega_{FD} phi_1^S/g','joint c'}, ...
    'Location','southwest');
exportgraphics(fig,fullfile(outputDir,'phase1_pair_inverse_gate.png'), ...
    'Resolution',220);
close(fig);

fig = figure('Color','w','Position',[100,100,1060,520]);
semilogy(spectra.kOverKp, ...
    spectra.eta_only_inversePhiResidualAmplitude,'LineWidth',1.1); hold on;
semilogy(spectra.kOverKp, ...
    spectra.phiS_only_inverseEtaResidualAmplitude,'LineWidth',1.1);
semilogy(spectra.kOverKp, ...
    spectra.joint_equal_weight_inverseEtaResidualAmplitude,'--', ...
    'LineWidth',1.2);
semilogy(spectra.kOverKp, ...
    spectra.joint_equal_weight_inversePhiResidualAmplitude,':', ...
    'LineWidth',1.3);
grid on; box on; xlabel('k/k_p'); ylabel('closure residual amplitude (m)');
title(sprintf('Ak_p=%.2f phase-1 pair residual spectra',akp));
legend({'eta-only: phi residual','phi-only: eta residual', ...
    'joint: eta residual','joint: phi residual'},'Location','best');
exportgraphics(fig,fullfile(outputDir,'phase1_pair_residual_spectra.png'), ...
    'Resolution',220);
close(fig);

ratio = complex(spectra.yPhiNormalizedReal,spectra.yPhiNormalizedImag)./...
    complex(spectra.yEtaReal,spectra.yEtaImag);
observedPairDifference = complex(spectra.yPhiNormalizedReal, ...
    spectra.yPhiNormalizedImag)-complex(spectra.yEtaReal,spectra.yEtaImag);
fig = figure('Color','w','Position',[100,80,1080,760]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile;
yyaxis left;
plot(spectra.kOverKp,abs(ratio),'LineWidth',1.0);
ylabel('|z_{phi}/eta|');
yyaxis right;
plot(spectra.kOverKp,angle(ratio).*180/pi,'LineWidth',1.0);
ylabel('arg(z_{phi}/eta) (deg)');
grid on; box on; xlabel('k/k_p');
title('Raw pair ratio on every retained native bin');
nexttile;
semilogy(spectra.kOverKp,abs(observedPairDifference), ...
    'LineWidth',1.15); hold on;
semilogy(spectra.kOverKp, ...
    spectra.raw_eta_primaryModelPairDifferenceAmplitude,'--', ...
    'LineWidth',1.15);
semilogy(spectra.kOverKp, ...
    spectra.joint_equal_weight_inverseModelPairDifferenceAmplitude,':', ...
    'LineWidth',1.25);
grid on; box on; xlabel('k/k_p'); ylabel('pair-difference amplitude (m)');
title('Observed pair difference versus complete cubic pair map; no fitting');
legend({'observed z_{phi}-eta','model from raw eta c', ...
    'model from joint c'},'Location','best');
exportgraphics(fig,fullfile(outputDir,'phase1_pair_ratio_and_model.png'), ...
    'Resolution',220);
close(fig);
end
