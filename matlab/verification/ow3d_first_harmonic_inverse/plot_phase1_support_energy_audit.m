% Plot whether the complete phase-1 sector is spectrally captured by the
% agreed k<=4 kp audit band and the fixed-low-edge 99.99% support rule.

close all;
here = fileparts(mfilename('fullpath'));
outputDir = fullfile(here,'outputs','time_frequency_phase2_audit');
t = readtable(fullfile(outputDir,'time_envelope_frequency_audit.csv'));
akpValues = [0.12,0.15,0.18];

fig = figure('Color','w','Position',[60 35 1500 1100]);
tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
for caseIndex=1:numel(akpValues)
    rows = t(t.Akp==akpValues(caseIndex),:);
    outsideFraction = rows.eta1EnergyAbove4./ ...
        (rows.eta1EnergyBelow4+rows.eta1EnergyAbove4);
    nexttile;
    semilogy(rows.timeOverTp,outsideFraction,'Color',[0.82 0.12 0.12], ...
        'LineWidth',1.4); hold on;
    xline(0,'k:','linear focus','HandleVisibility','off');
    grid on; box on; xlim([min(rows.timeOverTp),max(rows.timeOverTp)]);
    ylabel('phase-1 energy fraction at k>4k_p');
    title(sprintf('Ak_p=%.2f: max outside fraction %.3g', ...
        akpValues(caseIndex),max(outsideFraction)));
    if caseIndex==numel(akpValues)
        xlabel('t/T_p relative to linear focus');
    end

    nexttile;
    yyaxis left;
    plot(rows.timeOverTp,rows.supportBinCount9999,'Color', ...
        [0.05 0.25 0.80],'LineWidth',1.4);
    ylabel('99.99% input bin count');
    yyaxis right;
    plot(rows.timeOverTp,rows.supportUpperKOverKp9999,'--', ...
        'Color',[0.90 0.47 0.05],'LineWidth',1.4);
    ylabel('upper input k/k_p');
    xline(0,'k:','HandleVisibility','off');
    grid on; box on; xlim([min(rows.timeOverTp),max(rows.timeOverTp)]);
    title('Fixed initialized low edge; no eta2 tuning');
    if caseIndex==numel(akpValues)
        xlabel('t/T_p relative to linear focus');
    end
end
exportgraphics(fig,fullfile(outputDir, ...
    'phase1_support_energy_time_scan.png'),'Resolution',220);
close(fig);

fprintf('Wrote phase-1 support audit figure to %s\n',outputDir);
