% Compare eta22 prediction and independent eta/phi diagnostics for the
% nested 150-, 200-, and 225-bin input-support sensitivity cases.

here = fileparts(mfilename('fullpath'));
counts = [150;200;225];
caseDirs = ["smoke_alpha8_akp015_kd5_step01200"; ...
    "smoke_alpha8_akp015_kd5_input200_step01200"; ...
    "smoke_alpha8_akp015_kd5_input225_step01200"];
g = 9.81;
h = 179.2115;
kp = 0.02790;
baseSpectrum = readtable(fullfile(here,'outputs',caseDirs(1), ...
    'sector_spectra.csv'));
baseSummary = readtable(fullfile(here,'outputs',caseDirs(1), ...
    'phase_gate_summary.csv'));
dk = baseSummary.dk(1);
firstMode = round(baseSummary.supportFirstK(1)/dk);
etaAmplitude = 2.*complex(baseSpectrum.eta1Real,baseSpectrum.eta1Imag);
phiAmplitude = 2.*complex(baseSpectrum.phi1Real,baseSpectrum.phi1Imag);
allPhase1 = baseSpectrum.k>0 & baseSpectrum.kOverKp<=4;
totalEtaEnergy = sum(abs(etaAmplitude(allPhase1)).^2);

rawL2 = zeros(size(counts));
inverseL2 = zeros(size(counts));
signFlipL2 = zeros(size(counts));
upperKp = zeros(size(counts));
etaPhiL2 = zeros(size(counts));
outsideInputL2 = zeros(size(counts));
for caseIndex=1:numel(counts)
    metrics = readtable(fullfile(here,'outputs',caseDirs(caseIndex), ...
        'eta22_comparison_metrics.csv'));
    rawL2(caseIndex) = metrics.relativeL2Full(1);
    inverseL2(caseIndex) = metrics.relativeL2Full(2);
    signFlipL2(caseIndex) = metrics.relativeL2Full(3);
    modes = (firstMode:(firstMode+counts(caseIndex)-1)).';
    indices = modes+1;
    k = baseSpectrum.k(indices);
    omega = sqrt(g.*k.*tanh(k.*h));
    phiLinear = -1i.*g./omega.*etaAmplitude(indices);
    etaPhiL2(caseIndex) = norm(phiAmplitude(indices)-phiLinear) ./ ...
        norm(phiAmplitude(indices));
    upperKp(caseIndex) = k(end)/kp;
    inputMask = false(height(baseSpectrum),1);
    inputMask(indices) = true;
    outside = allPhase1 & ~inputMask;
    outsideInputL2(caseIndex) = sqrt(sum(abs(etaAmplitude(outside)).^2) ./ ...
        totalEtaEnergy);
end

scan = table(counts,upperKp,rawL2,inverseL2,signFlipL2, ...
    etaPhiL2,outsideInputL2, ...
    'VariableNames', {'inputBinCount','inputUpperKOverKp', ...
    'eta22RawRelativeL2','eta22C31InverseRelativeL2', ...
    'eta22SignFlipRelativeL2','etaPhiPairRelativeL2OnInput', ...
    'eta1OutsideInputRelativeL2To4Kp'});
outputDir = fullfile(here,'outputs',caseDirs(1));
writetable(scan,fullfile(outputDir,'input_support_sensitivity.csv'));

fig = figure('Color','w','Position',[80 80 1350 820]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile;
plot(counts,100.*rawL2,'o-','Color',[0.05 0.25 0.80], ...
    'LineWidth',1.4,'MarkerSize',7); hold on;
plot(counts,100.*inverseL2,'s--','Color',[0.82 0.12 0.12], ...
    'LineWidth',1.5,'MarkerSize',7);
plot(counts,100.*signFlipL2,'^-.','Color',[0.00 0.55 0.20], ...
    'LineWidth',1.3,'MarkerSize',7);
grid on; box on; xlim([140 235]);
ylabel('eta22 full relative L2 (%)');
title('Primary input-support sensitivity; eta22 is evaluation only, not support tuning');
legend('raw phase-1 input','finite-depth C31 inverse','sign-flipped C31', ...
    'Location','northeast');
for caseIndex=1:numel(counts)
    text(counts(caseIndex),100.*inverseL2(caseIndex), ...
        sprintf('  %.2f%%',100.*inverseL2(caseIndex)), ...
        'VerticalAlignment','bottom');
end

nexttile;
yyaxis left;
plot(counts,100.*outsideInputL2,'o-','Color',[0.52 0.18 0.70], ...
    'LineWidth',1.4,'MarkerSize',7);
ylabel('eta1 outside selected input relative L2 (%)');
yyaxis right;
plot(counts,100.*etaPhiL2,'s--','Color',[0.90 0.47 0.05], ...
    'LineWidth',1.5,'MarkerSize',7);
ylabel('eta-phi pair relative L2 on selected input (%)');
ylim([0 5]);
grid on; box on; xlim([140 235]); xlabel('input bin count');
title('Phase-1-only support diagnostics');
for caseIndex=1:numel(counts)
    text(counts(caseIndex),100.*etaPhiL2(caseIndex), ...
        sprintf('  upper %.2fk_p',upperKp(caseIndex)), ...
        'VerticalAlignment','bottom');
end
exportgraphics(fig,fullfile(outputDir, ...
    'input_support_sensitivity.png'),'Resolution',220);
close(fig);

disp(scan);
fprintf('Wrote support sensitivity outputs to %s\n',outputDir);
