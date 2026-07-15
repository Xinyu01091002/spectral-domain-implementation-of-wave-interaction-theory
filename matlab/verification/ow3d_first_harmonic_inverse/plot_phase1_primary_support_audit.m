% Plot how much OW3D phase-1 content lies outside the initialized primary band.
% This is a support audit only; it does not redefine the inverse unknown c.

here = fileparts(mfilename('fullpath'));
caseNames = ["Alpha=8, Ak_p=0.10", "Alpha=8, Ak_p=0.15"];
caseDirs = ["smoke_alpha8_akp010_kd5_step01200", ...
    "smoke_alpha8_akp015_kd5_step01200"];
colors = [0.10 0.35 0.80; 0.82 0.12 0.12];
kp = 0.02790;
cutoffKp = 4;

data = cell(2,1);
summaryRows = cell(2,1);
for caseIndex = 1:2
    outputDir = fullfile(here, 'outputs', caseDirs(caseIndex));
    spectrum = readtable(fullfile(outputDir, 'sector_spectra.csv'));
    gate = readtable(fullfile(outputDir, 'phase_gate_summary.csv'));
    mask = spectrum.k > 0 & spectrum.kOverKp <= cutoffKp;
    q = spectrum.kOverKp(mask);
    amplitude = spectrum.eta1Amplitude(mask);
    inside = logical(spectrum.inPrimarySupport(mask));
    totalEnergy = sum(amplitude.^2);
    outsideEnergy = sum(amplitude(~inside).^2);
    low = spectrum.k(mask) < gate.supportLowerBound(1);
    high = spectrum.k(mask) > gate.supportUpperBound(1);
    cumulativeOutsideL2 = sqrt(cumsum((amplitude.^2).*(~inside)) ./ totalEnergy);
    data{caseIndex} = struct('q',q,'amplitude',amplitude,'inside',inside, ...
        'cumulativeOutsideL2',cumulativeOutsideL2);
    summaryRows{caseIndex} = table(caseNames(caseIndex), gate.supportBinCount(1), ...
        nnz(mask), sqrt(outsideEnergy/totalEnergy), outsideEnergy/totalEnergy, ...
        sqrt(sum(amplitude(low).^2)/totalEnergy), ...
        sqrt(sum(amplitude(high).^2)/totalEnergy), ...
        'VariableNames', {'caseName','primaryBinCount','nativeBinsTo4Kp', ...
        'outsidePrimaryRelativeL2','outsidePrimaryEnergyFraction', ...
        'lowSideRelativeL2','highSideRelativeL2'});
end
summary = vertcat(summaryRows{:});
outputDir = fullfile(here, 'outputs', caseDirs(2));
writetable(summary, fullfile(outputDir, 'phase1_primary_support_audit.csv'));

gate = readtable(fullfile(outputDir, 'phase_gate_summary.csv'));
supportQ = [gate.supportLowerBound(1), gate.supportUpperBound(1)]./kp;
c31ReachQ = max(0, (2*gate.supportLastK(1)-gate.supportFirstK(1))/kp);

fig = figure('Color','w','Position',[80 80 1450 850]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile;
for caseIndex = 1:2
    semilogy(data{caseIndex}.q, data{caseIndex}.amplitude, ...
        'Color', colors(caseIndex,:), 'LineWidth', 1.25, ...
        'DisplayName', caseNames(caseIndex));
    hold on;
end
grid on; box on; xlim([0 cutoffKp]);
peak = max(data{2}.amplitude);
ylim([peak*1e-6, peak*2]);
xline(supportQ(1), 'k--', 'primary lower edge', ...
    'LabelVerticalAlignment','bottom','HandleVisibility','off');
xline(supportQ(2), 'k--', 'primary upper edge', ...
    'LabelVerticalAlignment','bottom','HandleVisibility','off');
xline(c31ReachQ, 'k:', 'max positive k_i+k_j-k_l', ...
    'LabelVerticalAlignment','middle','HandleVisibility','off');
ylabel('|eta_1(k)| complex amplitude (m)');
title('OW3D phase-1 spectrum on all native bins; no interpolation or filtering');
legend('Location','southwest');

nexttile;
for caseIndex = 1:2
    plot(data{caseIndex}.q, 100.*data{caseIndex}.cumulativeOutsideL2, ...
        'Color', colors(caseIndex,:), 'LineWidth', 1.5, ...
        'DisplayName', sprintf('%s: final %.3f%%', caseNames(caseIndex), ...
        100*summary.outsidePrimaryRelativeL2(caseIndex)));
    hold on;
end
xline(supportQ(1), 'k--', 'HandleVisibility','off');
xline(supportQ(2), 'k--', 'HandleVisibility','off');
xline(c31ReachQ, 'k:', 'HandleVisibility','off');
grid on; box on; xlim([0 cutoffKp]); ylim([0 8]);
xlabel('k/k_p'); ylabel('cumulative outside-primary relative L2 (%)');
title(sprintf(['Only %d initialized primary bins are used by the current inverse; ', ...
    '%d native bins lie below 4k_p'], summary.primaryBinCount(2), ...
    summary.nativeBinsTo4Kp(2)));
legend('Location','northwest');
exportgraphics(fig, fullfile(outputDir, ...
    'phase1_primary_support_audit.png'), 'Resolution', 220);
close(fig);

disp(summary);
fprintf('C31 positive target reach from initialized support: k/kp <= %.6f\n', ...
    c31ReachQ);
fprintf('Wrote support audit to %s\n', outputDir);
