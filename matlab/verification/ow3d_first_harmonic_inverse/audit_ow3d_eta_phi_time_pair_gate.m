function audit_ow3d_eta_phi_time_pair_gate
%AUDIT_OW3D_ETA_PHI_TIME_PAIR_GATE Initial-to-focus pair consistency.
%   Compares the same Alpha=8, Akp=0.10, kp*h=5 four-phase case at the
%   initialized t=-40Tp snapshot and nominal linear focus.  This separates
%   a persistent output convention error from pair content generated during
%   nonlinear evolution.

scriptDir = fileparts(mfilename('fullpath'));
outputRoot = fullfile(scriptDir,'outputs');
initialDir = fullfile(outputRoot,'pair_time_alpha8_akp010_kd5_step00000');
focusDir = fullfile(outputRoot,'energy9999_alpha8_akp010_kd5_step01200');
assert(isfile(fullfile(initialDir,'sector_spectra.csv')), ...
    'ow3d_pair_time:initialMissing', ...
    'Run the step-00000 four-phase gate before this audit.');
assert(isfile(fullfile(focusDir,'sector_spectra.csv')), ...
    'ow3d_pair_time:focusMissing', ...
    'Run the approved energy9999 focus case before this audit.');
auditDir = fullfile(outputRoot,'deepwater_eta_phi_pair_time_gate');
if ~isfolder(auditDir)
    mkdir(auditDir);
end

directories = {initialDir;focusDir};
snapshot = ["initial_t_minus_40Tp";"nominal_linear_focus"];
timeOverTp = [-40;0];
pairRelativeL2 = zeros(2,1);
pairCoherence = zeros(2,1);
amplitudeRatioRms = zeros(2,1);
phaseRatioRmsDeg = zeros(2,1);
spectral = cell(2,1);
g = 9.81;
for q = 1:2
    spectrum = readtable(fullfile(directories{q},'sector_spectra.csv'));
    summary = readtable(fullfile(directories{q},'phase_gate_summary.csv'));
    eta = 2.*complex(spectrum.eta1Real,spectrum.eta1Imag);
    phiS = 2.*complex(spectrum.phi1Real,spectrum.phi1Imag);
    omega = sqrt(g.*spectrum.k.*tanh(spectrum.k.*summary.h(1)));
    zPhi = complex(zeros(size(phiS)));
    positive = spectrum.k > 0;
    zPhi(positive) = 1i.*omega(positive)./g.*phiS(positive);
    kOverKp = spectrum.k./summary.kp(1);
    band = kOverKp >= 0.5 & kOverKp <= 1.5;
    ratio = zPhi(band)./eta(band);
    weight = abs(eta(band)).^2;
    pairRelativeL2(q) = norm(zPhi(band)-eta(band))./norm(eta(band));
    pairCoherence(q) = abs(zPhi(band)'*eta(band))./...
        (norm(zPhi(band)).*norm(eta(band)));
    amplitudeRatioRms(q) = sqrt(sum(weight.*(abs(ratio)-1).^2)./sum(weight));
    phaseRatioRmsDeg(q) = sqrt(sum(weight.*angle(ratio).^2)./sum(weight)).*180/pi;
    spectral{q} = table(kOverKp(band),abs(eta(band)),abs(zPhi(band)), ...
        abs(zPhi(band)-eta(band)),abs(ratio),angle(ratio).*180/pi, ...
        'VariableNames', {'kOverKp','etaAmplitude','phiNormalizedAmplitude', ...
        'pairDifferenceAmplitude','amplitudeRatio','phaseRatioDeg'});
end

metrics = table(snapshot,timeOverTp,pairRelativeL2,pairCoherence, ...
    amplitudeRatioRms,phaseRatioRmsDeg);
writetable(metrics,fullfile(auditDir,'eta_phi_time_pair_metrics.csv'));
initialSpectrum = spectral{1};
focusSpectrum = spectral{2};
writetable(initialSpectrum,fullfile(auditDir,'initial_pair_spectrum.csv'));
writetable(focusSpectrum,fullfile(auditDir,'focus_pair_spectrum.csv'));

fig = figure('Color','w','Position',[80,80,1100,760]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
nexttile;
semilogy(initialSpectrum.kOverKp,initialSpectrum.pairDifferenceAmplitude, ...
    'LineWidth',1.1); hold on;
semilogy(focusSpectrum.kOverKp,focusSpectrum.pairDifferenceAmplitude, ...
    'LineWidth',1.1);
grid on; box on; xlabel('k/k_p'); ylabel('|z_{phi}-eta| (m)');
title('Pair-difference spectrum');
legend({'t=-40T_p','focus'},'Location','best');
nexttile;
plot(initialSpectrum.kOverKp,initialSpectrum.amplitudeRatio, ...
    'LineWidth',1.0); hold on;
plot(focusSpectrum.kOverKp,focusSpectrum.amplitudeRatio,'LineWidth',1.0);
grid on; box on; xlabel('k/k_p'); ylabel('|z_{phi}/eta|');
title('Per-bin amplitude ratio');
nexttile;
plot(initialSpectrum.kOverKp,initialSpectrum.phaseRatioDeg, ...
    'LineWidth',1.0); hold on;
plot(focusSpectrum.kOverKp,focusSpectrum.phaseRatioDeg,'LineWidth',1.0);
grid on; box on; xlabel('k/k_p'); ylabel('phase ratio (deg)');
title('Per-bin phase ratio');
nexttile;
bar(categorical(snapshot),100.*pairRelativeL2);
grid on; box on; ylabel('pair relative L_2 (%)');
title('Same output convention before and after evolution');
exportgraphics(fig,fullfile(auditDir,'eta_phi_initial_to_focus_pair_gate.png'), ...
    'Resolution',220);
close(fig);

fprintf('OW3D eta/phiS initial-to-focus pair gate\n');
disp(metrics);
end
