function run_ow3d_deepwater_pair_forward_case(akp)
%RUN_OW3D_DEEPWATER_PAIR_FORWARD_CASE Independent phase-2/3 pair test.
%   Compares five primary-coordinate routes without using OW3D phase-2 or
%   phase-3 data to define any inverse:
%     raw eta1; finite-depth C31 eta inverse; deep-water pair eta-only;
%     deep-water pair phiS-only; fixed equal-weight joint pair inverse.
%   Both eta and phiS superharmonics are evaluated on the native grid.

if nargin < 1
    akp = 0.10;
end
scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(fileparts(scriptDir));
run(fullfile(matlabDir,'setup_paths.m'));
addpath(scriptDir);

sourceDir = fullfile(scriptDir,'outputs',sprintf( ...
    'energy9999_alpha8_akp%03d_kd5_step01200',round(100.*akp)));
pairDir = fullfile(scriptDir,'outputs',sprintf( ...
    'deepwater_pair_inverse_alpha8_akp%03d_kd5_step01200', ...
    round(100.*akp)));
assert(isfile(fullfile(pairDir,'phase1_pair_inverse_spectra.csv')), ...
    'ow3d_pair_forward:inverseMissing', ...
    'Run run_ow3d_deepwater_pair_inverse_case first.');
outputDir = fullfile(scriptDir,'outputs',sprintf( ...
    'deepwater_pair_forward_alpha8_akp%03d_kd5_step01200', ...
    round(100.*akp)));
if ~isfolder(outputDir)
    mkdir(outputDir);
end

sector = readtable(fullfile(sourceDir,'sector_spectra.csv'));
summary = readtable(fullfile(sourceDir,'phase_gate_summary.csv'));
pair = readtable(fullfile(pairDir,'phase1_pair_inverse_spectra.csv'));
oldC31 = readtable(fullfile(sourceDir,'eta33_primary_coordinate_spectra.csv'));
assert(height(pair) == height(oldC31) && ...
    max(abs(pair.k-oldC31.k)) < 1e-14, ...
    'ow3d_pair_forward:primaryGrid', ...
    'The pair and finite-depth C31 primary grids differ.');

g = 9.81;
h = summary.h(1);
kp = summary.kp(1);
dk = summary.dk(1);
Nx = summary.fftNx(1);
dx = summary.dx(1);
primaryK = pair.k;
route = ["raw_eta1";"finite_depth_C31_eta_inverse"; ...
    "deepwater_pair_eta_only";"deepwater_pair_phiS_only"; ...
    "deepwater_pair_joint_equal"];
shortName = {'raw','fdC31','dwEta','dwPhi','joint'};
c = complex(zeros(height(pair),numel(route)));
c(:,1) = complex(pair.yEtaReal,pair.yEtaImag);
c(:,2) = complex(oldC31.c31InverseReal,oldC31.c31InverseImag);
c(:,3) = complex(pair.eta_only_inverseCReal,pair.eta_only_inverseCImag);
c(:,4) = complex(pair.phiS_only_inverseCReal,pair.phiS_only_inverseCImag);
c(:,5) = complex(pair.joint_equal_weight_inverseCReal, ...
    pair.joint_equal_weight_inverseCImag);

prediction2 = cell(numel(route),1);
prediction3 = cell(numel(route),1);
for q = 1:numel(route)
    fprintf('Predicting MF12 eta/phiS order 2: %s\n',route(q));
    prediction2{q} = ow3d_predict_mf12_superharmonic_pair_1d( ...
        c(:,q),primaryK,g,h,Nx,dk,2);
    fprintf('Predicting MF12 eta/phiS order 3: %s\n',route(q));
    prediction3{q} = ow3d_predict_mf12_superharmonic_pair_1d( ...
        c(:,q),primaryK,g,h,Nx,dk,3);
end

observed = build_observed_spectra(sector,Nx);
modeK = (0:Nx-1).'.*dk;
positive = (0:Nx-1).' <= Nx/2;
mask2 = positive & modeK > 0 & modeK./kp <= 5;
mask3 = positive & modeK./kp >= 2.5 & modeK./kp <= 6;
x = (0:Nx-1).'.*dx;
focusMask = abs(x-11530.433252) <= 3.*(2*pi/kp);

metricRows = cell(4.*numel(route),1);
row = 0;
fields = struct;
fields.eta2Observed = reconstruct_cut(observed.eta2,mask2);
fields.phi2Observed = reconstruct_cut(observed.phi2,mask2);
fields.eta3Observed = reconstruct_cut(observed.eta3,mask3);
fields.phi3Observed = reconstruct_cut(observed.phi3,mask3);
for q = 1:numel(route)
    fields.eta2{q} = reconstruct_cut(prediction2{q}.etaSpectrum,mask2);
    fields.phi2{q} = reconstruct_cut(prediction2{q}.phiSSpectrum,mask2);
    fields.eta3{q} = reconstruct_cut(prediction3{q}.etaSpectrum,mask3);
    fields.phi3{q} = reconstruct_cut(prediction3{q}.phiSSpectrum,mask3);
    row = row+1;
    metricRows{row} = metric_row(route(q),"eta",2,"0<k/kp<=5", ...
        prediction2{q}.etaSpectrum,observed.eta2,mask2, ...
        fields.eta2{q},fields.eta2Observed,focusMask);
    row = row+1;
    metricRows{row} = metric_row(route(q),"phiS",2,"0<k/kp<=5", ...
        prediction2{q}.phiSSpectrum,observed.phi2,mask2, ...
        fields.phi2{q},fields.phi2Observed,focusMask);
    row = row+1;
    metricRows{row} = metric_row(route(q),"eta",3,"2.5<=k/kp<=6", ...
        prediction3{q}.etaSpectrum,observed.eta3,mask3, ...
        fields.eta3{q},fields.eta3Observed,focusMask);
    row = row+1;
    metricRows{row} = metric_row(route(q),"phiS",3,"2.5<=k/kp<=6", ...
        prediction3{q}.phiSSpectrum,observed.phi3,mask3, ...
        fields.phi3{q},fields.phi3Observed,focusMask);
end
metrics = vertcat(metricRows{:});
metrics.Akp(:) = akp;
writetable(metrics,fullfile(outputDir,'eta_phi_superharmonic_metrics.csv'));

[spectrumTable,waveformTable] = build_output_tables( ...
    sector,observed,prediction2,prediction3,fields,x,kp,shortName);
writetable(spectrumTable,fullfile(outputDir,'eta_phi_superharmonic_spectra.csv'));
writetable(waveformTable,fullfile(outputDir,'eta_phi_superharmonic_waveforms.csv'));
plot_order_pair(2,mask2,modeK./kp,x,kp,observed,prediction2,fields, ...
    route,outputDir,akp);
plot_order_pair(3,mask3,modeK./kp,x,kp,observed,prediction3,fields, ...
    route,outputDir,akp);

fprintf('OW3D independent eta/phiS superharmonic comparison, Akp=%.2f\n',akp);
disp(metrics(:,{'route','variable','phaseOrder','complexSpectrumRelativeL2', ...
    'amplitudeSpectrumRelativeL2','waveformRelativeL2','focusRelativeL2'}));
fprintf('Output: %s\n',outputDir);
end

function observed = build_observed_spectra(sector,Nx)
nPositive = height(sector);
observed.eta2 = complex(zeros(Nx,1));
observed.phi2 = complex(zeros(Nx,1));
observed.eta3 = complex(zeros(Nx,1));
observed.phi3 = complex(zeros(Nx,1));
observed.eta2(1:nPositive) = 2.*complex(sector.eta2Real,sector.eta2Imag);
observed.phi2(1:nPositive) = 2.*complex(sector.phi2Real,sector.phi2Imag);
observed.eta3(1:nPositive) = 2.*complex(sector.eta3Real,sector.eta3Imag);
observed.phi3(1:nPositive) = 2.*complex(sector.phi3Real,sector.phi3Imag);
observed.eta2([1,nPositive]) = 0;
observed.phi2([1,nPositive]) = 0;
observed.eta3([1,nPositive]) = 0;
observed.phi3([1,nPositive]) = 0;
end

function field = reconstruct_cut(spectrum,mask)
cut = spectrum;
cut(~mask) = 0;
field = real(ifft(cut)).*numel(cut);
end

function row = metric_row(route,variable,phaseOrder,bandLabel, ...
    candidateSpectrum,referenceSpectrum,mask,candidate,reference,focusMask)
candidateBand = candidateSpectrum(mask);
referenceBand = referenceSpectrum(mask);
residual = candidate-reference;
candidateFocus = candidate(focusMask);
referenceFocus = reference(focusMask);
centredCandidate = candidateFocus-mean(candidateFocus);
centredReference = referenceFocus-mean(referenceFocus);
correlation = real(centredCandidate'*centredReference)./...
    max(norm(centredCandidate).*norm(centredReference),eps);
scale = real(candidateBand'*referenceBand)./...
    max(real(candidateBand'*candidateBand),eps);
row = table(route,variable,phaseOrder,bandLabel, ...
    norm(candidateBand-referenceBand)./max(norm(referenceBand),eps), ...
    norm(abs(candidateBand)-abs(referenceBand))./...
        max(norm(abs(referenceBand)),eps), ...
    norm(residual)./max(norm(reference),eps), ...
    norm(candidateFocus-referenceFocus)./max(norm(referenceFocus),eps), ...
    correlation,scale, ...
    'VariableNames', {'route','variable','phaseOrder','comparisonBand', ...
    'complexSpectrumRelativeL2','amplitudeSpectrumRelativeL2', ...
    'waveformRelativeL2','focusRelativeL2','focusCorrelation', ...
    'optimalScaleDiagnostic'});
end

function [spectrumTable,waveformTable] = build_output_tables( ...
    sector,observed,prediction2,prediction3,fields,x,kp,shortName)
nPositive = height(sector);
spectrumTable = table(sector.k,sector.k./kp, ...
    real(observed.eta2(1:nPositive)),imag(observed.eta2(1:nPositive)), ...
    abs(observed.eta2(1:nPositive)),real(observed.phi2(1:nPositive)), ...
    imag(observed.phi2(1:nPositive)),abs(observed.phi2(1:nPositive)), ...
    real(observed.eta3(1:nPositive)),imag(observed.eta3(1:nPositive)), ...
    abs(observed.eta3(1:nPositive)),real(observed.phi3(1:nPositive)), ...
    imag(observed.phi3(1:nPositive)),abs(observed.phi3(1:nPositive)), ...
    'VariableNames', {'k','kOverKp','ow3dEta2Real','ow3dEta2Imag', ...
    'ow3dEta2Amp','ow3dPhi2Real','ow3dPhi2Imag','ow3dPhi2Amp', ...
    'ow3dEta3Real','ow3dEta3Imag','ow3dEta3Amp', ...
    'ow3dPhi3Real','ow3dPhi3Imag','ow3dPhi3Amp'});
for q = 1:numel(shortName)
    spectrumTable.([shortName{q},'Eta2Real']) = ...
        real(prediction2{q}.etaSpectrum(1:nPositive));
    spectrumTable.([shortName{q},'Eta2Imag']) = ...
        imag(prediction2{q}.etaSpectrum(1:nPositive));
    spectrumTable.([shortName{q},'Phi2Real']) = ...
        real(prediction2{q}.phiSSpectrum(1:nPositive));
    spectrumTable.([shortName{q},'Phi2Imag']) = ...
        imag(prediction2{q}.phiSSpectrum(1:nPositive));
    spectrumTable.([shortName{q},'Eta3Real']) = ...
        real(prediction3{q}.etaSpectrum(1:nPositive));
    spectrumTable.([shortName{q},'Eta3Imag']) = ...
        imag(prediction3{q}.etaSpectrum(1:nPositive));
    spectrumTable.([shortName{q},'Phi3Real']) = ...
        real(prediction3{q}.phiSSpectrum(1:nPositive));
    spectrumTable.([shortName{q},'Phi3Imag']) = ...
        imag(prediction3{q}.phiSSpectrum(1:nPositive));
end
[~,focusIndex] = max(abs(hilbert(fields.eta2Observed)));
N = numel(x);
index = mod((0:N-1).'-focusIndex+floor(N/2),N)+1;
xRelative = ((0:N-1).'-floor(N/2)).*(x(2)-x(1));
waveformTable = table(xRelative,xRelative./(2*pi/kp), ...
    fields.eta2Observed(index),fields.phi2Observed(index), ...
    fields.eta3Observed(index),fields.phi3Observed(index), ...
    'VariableNames', {'xRelative','xOverLambdaP','ow3dEta2','ow3dPhi2', ...
    'ow3dEta3','ow3dPhi3'});
for q = 1:numel(shortName)
    waveformTable.([shortName{q},'Eta2']) = fields.eta2{q}(index);
    waveformTable.([shortName{q},'Phi2']) = fields.phi2{q}(index);
    waveformTable.([shortName{q},'Eta3']) = fields.eta3{q}(index);
    waveformTable.([shortName{q},'Phi3']) = fields.phi3{q}(index);
end
end

function plot_order_pair(order,mask,kOverKp,x,kp,observed,prediction, ...
    fields,route,outputDir,akp)
if order == 2
    etaObserved = fields.eta2Observed;
    phiObserved = fields.phi2Observed;
    etaPredicted = fields.eta2;
    phiPredicted = fields.phi2;
    etaSpectrum = observed.eta2;
    phiSpectrum = observed.phi2;
    suffix = '22';
else
    etaObserved = fields.eta3Observed;
    phiObserved = fields.phi3Observed;
    etaPredicted = fields.eta3;
    phiPredicted = fields.phi3;
    etaSpectrum = observed.eta3;
    phiSpectrum = observed.phi3;
    suffix = '33';
end
[~,focusIndex] = max(abs(hilbert(etaObserved)));
N = numel(x);
index = mod((0:N-1).'-focusIndex+floor(N/2),N)+1;
xOverLambda = ((0:N-1).'-floor(N/2)).*(x(2)-x(1))./(2*pi/kp);
window = abs(xOverLambda) <= 3;
colors = lines(numel(route)+1);
fig = figure('Color','w','Position',[50,60,1280,800]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
nexttile;
plot(xOverLambda(window),etaObserved(index(window)),'k', ...
    'LineWidth',1.6); hold on;
for q = 1:numel(route)
    plot(xOverLambda(window),etaPredicted{q}(index(window)), ...
        'Color',colors(q,:),'LineWidth',1.0);
end
grid on; box on; xlabel('(x-x_f)/lambda_p'); ylabel('eta (m)');
title(sprintf('eta_{%s} waveform, Ak_p=%.2f',suffix,akp));
nexttile;
plot(xOverLambda(window),phiObserved(index(window)),'k', ...
    'LineWidth',1.6); hold on;
for q = 1:numel(route)
    plot(xOverLambda(window),phiPredicted{q}(index(window)), ...
        'Color',colors(q,:),'LineWidth',1.0);
end
grid on; box on; xlabel('(x-x_f)/lambda_p'); ylabel('phi^S (m^2/s)');
title(sprintf('phi^S_{%s} waveform',suffix));
nexttile;
semilogy(kOverKp(mask),abs(etaSpectrum(mask)),'k','LineWidth',1.6); hold on;
for q = 1:numel(route)
    semilogy(kOverKp(mask),abs(prediction{q}.etaSpectrum(mask)), ...
        'Color',colors(q,:),'LineWidth',1.0);
end
grid on; box on; xlabel('k/k_p'); ylabel('|eta| (m)');
title(sprintf('eta_{%s} native-bin spectrum',suffix));
nexttile;
semilogy(kOverKp(mask),abs(phiSpectrum(mask)),'k','LineWidth',1.6); hold on;
for q = 1:numel(route)
    semilogy(kOverKp(mask),abs(prediction{q}.phiSSpectrum(mask)), ...
        'Color',colors(q,:),'LineWidth',1.0);
end
grid on; box on; xlabel('k/k_p'); ylabel('|phi^S| (m^2/s)');
title(sprintf('phi^S_{%s} native-bin spectrum',suffix));
legend(["OW3D";route],'Interpreter','none','Location','best');
exportgraphics(fig,fullfile(outputDir,sprintf( ...
    'eta_phi_%s_five_route_comparison.png',suffix)),'Resolution',220);
close(fig);
end
