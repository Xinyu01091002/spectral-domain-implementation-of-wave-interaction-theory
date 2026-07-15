function result = run_ow3d_eta33_c31_case(caseOutputDir)
%RUN_OW3D_ETA33_C31_CASE Test C31 inverse effect on MF12 eta33.
%   Reads an already gated OW3D/C31 case. The inverse is defined only from
%   phase-1 eta. MF12 order-3 superharmonic branches are then predicted from
%   the raw phase-1 input and from the inverse-corrected c. OW3D phase-3 is
%   never used to define the inverse.
%
%   Two comparisons are exported:
%     1. the unfiltered phase-3 sector, retained as a bookkeeping baseline;
%     2. the established QL eta33 band 2.5 <= k/kp <= 6, used only after
%        prediction and applied identically to OW3D/raw/C31 spectra.

here = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(fileparts(here));
run(fullfile(matlabDirectory,'setup_paths.m'));
assert(isfolder(caseOutputDir), 'ow3d_eta33:caseDir', ...
    'Missing case output directory %s.',caseOutputDir);

diaryPath = fullfile(caseOutputDir,'eta33_c31_run.log');
if isfile(diaryPath), delete(diaryPath); end
diary(diaryPath);
cleanupDiary = onCleanup(@() diary('off'));

spectra = readtable(fullfile(caseOutputDir,'sector_spectra.csv'));
summary = readtable(fullfile(caseOutputDir,'phase_gate_summary.csv'));
support = readtable(fullfile(caseOutputDir, ...
    'phase1_energy9999_support_selection.csv'));
N = summary.fftNx(1);
dk = summary.dk(1);
kp = summary.kp(1);
h = summary.h(1);
g = 9.81;
k = spectra.k;
q = spectra.kOverKp;
x = (0:N-1).'*summary.dx(1);
lambda = 2*pi/kp;

supportIndices = find(logical(spectra.inPrimarySupport) & k>0);
primaryK = k(supportIndices);
y1Spectrum = complex(zeros(N,1));
y1Spectrum(1:height(spectra)) = 2*complex( ...
    spectra.eta1Real,spectra.eta1Imag);
y1Spectrum([1,N/2+1]) = 0;
y1 = y1Spectrum(supportIndices);
assert(numel(y1)==support.inputBinCount(1), ...
    'ow3d_eta33:supportCount','Support-selection count mismatch.');
supportBounds = [primaryK(1)-dk/2,primaryK(end)+dk/2];

planPath = fullfile(here,'outputs','shared_c31_plans',sprintf( ...
    'c31_kernel_plan_n%d_kd%.0f.mat',numel(primaryK),summary.kd(1)));
assert(isfile(planPath),'ow3d_eta33:plan', ...
    'Missing cached C31 plan %s.',planPath);
loaded = load(planPath,'plan');
plan = loaded.plan;
assert(plan.version==2 && plan.N==numel(primaryK) && ...
    max(abs(plan.k-primaryK))<1e-14 && ...
    max(abs(plan.supportBounds-supportBounds))<1e-14 && ...
    plan.g==g && plan.h==h && plan.kp==kp, ...
    'ow3d_eta33:stalePlan','Cached C31 plan does not match this case.');

% Strong finite-depth/high-steepness cases can remain contractive while
% needing more than 50 undamped Picard steps (kp*h=1, Akp=0.18 needs 62).
[c,trace] = picard_inverse(plan,y1,1e-11,200);
writetable(trace,fullfile(caseOutputDir,'eta33_c31_inverse_trace.csv'));
[c31,~] = ow3d_apply_c31_kernel_plan_fd_density_1d(plan,c);
inverseResidual = norm(c+c31-y1)/norm(y1);

fprintf('OW3D/MF12 eta33 C31 comparison\n');
fprintf('Akp %.3f, step %d, primary bins %d\n', ...
    summary.Akp(1),summary.step(1),numel(primaryK));
fprintf('C31 inverse residual %.3e in %d iterations\n', ...
    inverseResidual,trace.iteration(end));

rawClock = tic;
eta33RawSpectrum = predict_eta33(y1,primaryK,g,h,N,dk);
rawSeconds = toc(rawClock);
c31Clock = tic;
eta33C31Spectrum = predict_eta33(c,primaryK,g,h,N,dk);
c31Seconds = toc(c31Clock);
fprintf('eta33 coefficient builds: raw %.3f s, C31 %.3f s\n', ...
    rawSeconds,c31Seconds);

ow3dSpectrum = complex(zeros(N,1));
ow3dSpectrum(1:height(spectra)) = 2*complex( ...
    spectra.eta3Real,spectra.eta3Imag);
ow3dSpectrum([1,N/2+1]) = 0;
ow3d = reconstruct(ow3dSpectrum);
raw = reconstruct(eta33RawSpectrum);
c31Field = reconstruct(eta33C31Spectrum);

eta1 = reconstruct(y1Spectrum);
[~,peakIndex] = max(abs(hilbert(eta1)));
peakX = x(peakIndex);
focusMask = abs(x-peakX)<=lambda;

bandMaskPositive = q>=2.5 & q<=6;
bandMask = false(N,1);
bandMask(1:height(spectra)) = bandMaskPositive;
reachableUpperKOverKp = 3*primaryK(end)/kp;
reachableBandMaskPositive = bandMaskPositive & q<=reachableUpperKOverKp;
reachableBandMask = false(N,1);
reachableBandMask(1:height(spectra)) = reachableBandMaskPositive;

ow3dBandSpectrum = ow3dSpectrum.*bandMask;
rawBandSpectrum = eta33RawSpectrum.*bandMask;
c31BandSpectrum = eta33C31Spectrum.*bandMask;
ow3dReachSpectrum = ow3dSpectrum.*reachableBandMask;
rawReachSpectrum = eta33RawSpectrum.*reachableBandMask;
c31ReachSpectrum = eta33C31Spectrum.*reachableBandMask;
ow3dBand = reconstruct(ow3dBandSpectrum);
rawBand = reconstruct(rawBandSpectrum);
c31Band = reconstruct(c31BandSpectrum);
ow3dReach = reconstruct(ow3dReachSpectrum);
rawReach = reconstruct(rawReachSpectrum);
c31Reach = reconstruct(c31ReachSpectrum);

positiveEnergy = abs(ow3dSpectrum(1:height(spectra))).^2;
phase3BandEnergyFraction = sum(positiveEnergy(bandMaskPositive)) / ...
    max(sum(positiveEnergy(q>0)),eps);
phase3ReachableBandEnergyFraction = ...
    sum(positiveEnergy(reachableBandMaskPositive)) / ...
    max(sum(positiveEnergy(q>0)),eps);

metrics = [metric_row("mf12_eta33_from_raw_phase1",rawBand,ow3dBand, ...
    rawBandSpectrum(1:height(spectra)), ...
    ow3dBandSpectrum(1:height(spectra)),focusMask,bandMaskPositive); ...
    metric_row("mf12_eta33_from_c31_inverse",c31Band,ow3dBand, ...
    c31BandSpectrum(1:height(spectra)), ...
    ow3dBandSpectrum(1:height(spectra)),focusMask,bandMaskPositive)];
metrics.relativeL2ReachableBand = [ ...
    norm(rawReach-ow3dReach)/max(norm(ow3dReach),eps); ...
    norm(c31Reach-ow3dReach)/max(norm(ow3dReach),eps)];
metrics.relativeL2FullPhase3Sector = [ ...
    norm(raw-ow3d)/max(norm(ow3d),eps); ...
    norm(c31Field-ow3d)/max(norm(ow3d),eps)];
metrics.phase3BandEnergyFraction(:) = phase3BandEnergyFraction;
metrics.phase3ReachableBandEnergyFraction(:) = ...
    phase3ReachableBandEnergyFraction;
metrics.reachableUpperKOverKp(:) = reachableUpperKOverKp;
metrics.Akp(:) = summary.Akp(1);
metrics.step(:) = summary.step(1);
writetable(metrics,fullfile(caseOutputDir,'eta33_c31_metrics.csv'));

primaryTable = table(primaryK,primaryK/kp,real(y1),imag(y1), ...
    abs(y1),real(c),imag(c),abs(c),real(c31),imag(c31),abs(c31), ...
    'VariableNames', {'k','kOverKp','rawEta1Real','rawEta1Imag', ...
    'rawEta1Amplitude','c31InverseReal','c31InverseImag', ...
    'c31InverseAmplitude','C31AtInverseReal','C31AtInverseImag', ...
    'C31AtInverseAmplitude'});
writetable(primaryTable,fullfile(caseOutputDir, ...
    'eta33_primary_coordinate_spectra.csv'));

waveformTable = table(x,ow3d,raw,c31Field,ow3dBand,rawBand,c31Band, ...
    'VariableNames', {'x_m','ow3dPhase3Unfiltered_m', ...
    'mf12Eta33RawUnfiltered_m','mf12Eta33C31Unfiltered_m', ...
    'ow3dEta33Band2p5to6_m','mf12Eta33RawBand2p5to6_m', ...
    'mf12Eta33C31Band2p5to6_m'});
writetable(waveformTable,fullfile(caseOutputDir, ...
    'eta33_c31_waveforms.csv'));

spectrumTable = table(k,k/kp,abs(ow3dSpectrum(1:height(spectra))), ...
    abs(eta33RawSpectrum(1:height(spectra))), ...
    abs(eta33C31Spectrum(1:height(spectra))), ...
    real(ow3dBandSpectrum(1:height(spectra))), ...
    imag(ow3dBandSpectrum(1:height(spectra))), ...
    real(rawBandSpectrum(1:height(spectra))), ...
    imag(rawBandSpectrum(1:height(spectra))), ...
    real(c31BandSpectrum(1:height(spectra))), ...
    imag(c31BandSpectrum(1:height(spectra))), ...
    'VariableNames', {'k','kOverKp','ow3dPhase3Amplitude', ...
    'mf12Eta33RawAmplitude','mf12Eta33C31Amplitude', ...
    'ow3dBandReal','ow3dBandImag','rawBandReal','rawBandImag', ...
    'c31BandReal','c31BandImag'});
writetable(spectrumTable,fullfile(caseOutputDir, ...
    'eta33_c31_spectra.csv'));

result = metrics;
result.inverseResidual(:) = inverseResidual;
result.rawBuildSeconds(:) = rawSeconds;
result.c31BuildSeconds(:) = c31Seconds;
disp(result);
end

function [c,trace] = picard_inverse(plan,y,tolerance,maxIterations)
c = y;
iteration = (0:maxIterations).';
residual = nan(maxIterations+1,1);
relativeUpdate = nan(maxIterations+1,1);
for step=0:maxIterations
    [c31,~] = ow3d_apply_c31_kernel_plan_fd_density_1d(plan,c);
    residual(step+1) = norm(c+c31-y)/max(norm(y),eps);
    if residual(step+1)<=tolerance
        trace = table(iteration(1:step+1),residual(1:step+1), ...
            relativeUpdate(1:step+1),'VariableNames', ...
            {'iteration','residual','relativeUpdate'});
        return;
    end
    candidate = y-c31;
    relativeUpdate(step+1) = norm(candidate-c)/max(norm(c),eps);
    c = candidate;
end
error('ow3d_eta33:inverse','Picard inverse did not converge.');
end

function spectrum = predict_eta33(c,k,g,h,Nx,dk)
coeffs = mf12_spectral_coefficients(3,g,h,real(c),imag(c), ...
    k,zeros(size(k)),0,0,struct('enable_subharmonic',false));
assert(coeffs.superharmonic_only,'ow3d_eta33:branches', ...
    'Expected superharmonic-only MF12 coefficients.');

targetK = [3*coeffs.kx(:);coeffs.kx_np2m(:); ...
    coeffs.kx_2npm(:);coeffs.kx_npmpp(:)];
values = [coeffs.G_3(:).*(coeffs.A_3(:)+1i*coeffs.B_3(:)); ...
    coeffs.G_np2m(:).*(coeffs.A_np2m(:)+1i*coeffs.B_np2m(:)); ...
    coeffs.G_2npm(:).*(coeffs.A_2npm(:)+1i*coeffs.B_2npm(:)); ...
    2*coeffs.G_npmpp(:).*(coeffs.A_npmpp(:)+1i*coeffs.B_npmpp(:))];
assert(all(isfinite(targetK)) && all(isfinite(values)), ...
    'ow3d_eta33:finite','Nonfinite MF12 eta33 coefficient.');
mode = round(targetK/dk);
assert(max(abs(targetK-mode*dk))<3e-11 && ...
    all(mode>0 & mode<Nx/2),'ow3d_eta33:deposition', ...
    'MF12 eta33 targets must lie exactly on positive OW3D bins.');
spectrum = accumarray(mode+1,values,[Nx,1],@sum,0);
end

function field = reconstruct(spectrum)
field = real(ifft(spectrum))*numel(spectrum);
end

function row = metric_row(route,candidate,reference, ...
    candidateSpectrum,referenceSpectrum,focusMask,spectrumMask)
residual = candidate-reference;
focusCandidate = candidate(focusMask);
focusReference = reference(focusMask);
centredCandidate = focusCandidate-mean(focusCandidate);
centredReference = focusReference-mean(focusReference);
correlation = real(centredCandidate'*centredReference) / ...
    max(norm(centredCandidate)*norm(centredReference),eps);
row = table(route,norm(residual)/max(norm(reference),eps), ...
    max(abs(residual))/max(max(abs(reference)),eps), ...
    norm(focusCandidate-focusReference)/max(norm(focusReference),eps), ...
    correlation,real(candidate'*reference)/max(real(candidate'*candidate),eps), ...
    norm(candidateSpectrum(spectrumMask)-referenceSpectrum(spectrumMask))/ ...
    max(norm(referenceSpectrum(spectrumMask)),eps), ...
    norm(abs(candidateSpectrum(spectrumMask))-abs(referenceSpectrum(spectrumMask)))/ ...
    max(norm(abs(referenceSpectrum(spectrumMask))),eps), ...
    'VariableNames', {'route','relativeL2Band','relativeLinfBand', ...
    'relativeL2FocusBand','correlationFocusBand','optimalScaleDiagnostic', ...
    'complexSpectrumRelativeL2Band','amplitudeSpectrumRelativeL2Band'});
end
