% Time/frequency audit for the Alpha=8, kp*h=5 high-steepness cases.
% Four-phase phase-2 contains every contribution with global phase order
% congruent to 2 modulo 4. This script therefore tests, but does not assume,
% whether a sixth-order-like contribution is visible near 6 kp.

close all;
here = fileparts(mfilename('fullpath'));
dataRoot = ['C:\Research\Creamer_derivation\matlab\', ...
    'quasi_linear_terms\ow3d_highsteepness'];
outputDir = fullfile(here,'outputs','time_frequency_phase2_audit');
if ~isfolder(outputDir), mkdir(outputDir); end

akpValues = [0.12,0.15,0.18];
phaseDeg = [0,90,180,270];
steps = (960:8:1440).';
kp = 0.02790;
Tp = 12.010552;
tInit = -480.422093;
dt = Tp/30;
focusX = 11530.433252;
energyFraction = 0.9999;

caseTime = cell(numel(akpValues),1);
snapshotCache = cell(numel(akpValues),2);
selectionRows = cell(numel(akpValues),1);

for caseIndex=1:numel(akpValues)
    akp = akpValues(caseIndex);
    nStep = numel(steps);
    focusEnvelope = zeros(nStep,1);
    globalEnvelope = zeros(nStep,1);
    globalEnvelopeX = zeros(nStep,1);
    eta1EnergyBelow4 = zeros(nStep,1);
    eta1EnergyAbove4 = zeros(nStep,1);
    eta2NormAll = zeros(nStep,1);
    eta2NormBelow5 = zeros(nStep,1);
    eta2NormAbove5 = zeros(nStep,1);
    eta2NormBand5to7 = zeros(nStep,1);
    eta2NormBand55to65 = zeros(nStep,1);
    supportBinCount9999 = zeros(nStep,1);
    supportUpperKOverKp9999 = zeros(nStep,1);

    for timeIndex=1:nStep
        [x,etaPhase] = read_four_phase_eta( ...
            dataRoot,akp,steps(timeIndex),phaseDeg);
        [etaPhaseGate,~] = remove_nyquist(etaPhase-mean(etaPhase,1));
        etaSector = separate_four_phase(etaPhaseGate);
        eta1 = etaSector(:,1);
        eta2 = etaSector(:,2);
        envelope = abs(hilbert(eta1));
        [~,focusIndex] = min(abs(x-focusX));
        focusEnvelope(timeIndex) = envelope(focusIndex);
        [globalEnvelope(timeIndex),globalIndex] = max(envelope);
        globalEnvelopeX(timeIndex) = x(globalIndex);

        N = numel(x);
        dx = mean(diff(x));
        dk = 2*pi/(N*dx);
        k = (0:N/2).'.*dk;
        q = k./kp;
        eta1Amp = 2.*fft(eta1)./N;
        eta2Amp = 2.*fft(eta2)./N;
        eta1Amp = eta1Amp(1:N/2+1);
        eta2Amp = eta2Amp(1:N/2+1);
        eta1Amp([1,end]) = 0;
        eta2Amp([1,end]) = 0;
        e1 = abs(eta1Amp).^2;
        e2 = abs(eta2Amp).^2;
        eta1EnergyBelow4(timeIndex) = sum(e1(q>0 & q<=4));
        eta1EnergyAbove4(timeIndex) = sum(e1(q>4));
        eta2NormAll(timeIndex) = sqrt(sum(e2(q>0)));
        eta2NormBelow5(timeIndex) = sqrt(sum(e2(q>0 & q<=5)));
        eta2NormAbove5(timeIndex) = sqrt(sum(e2(q>5)));
        eta2NormBand5to7(timeIndex) = sqrt(sum(e2(q>=5 & q<=7)));
        eta2NormBand55to65(timeIndex) = sqrt(sum(e2(q>=5.5 & q<=6.5)));
        firstMode = 28;
        lastCutMode = find(q<=4,1,'last')-1;
        totalEnergy = sum(e1(q>0 & q<=4));
        cumulative = cumsum(e1((firstMode+1):(lastCutMode+1)))./totalEnergy;
        relativeLast = find(cumulative>=energyFraction,1,'first');
        if isempty(relativeLast)
            supportBinCount9999(timeIndex) = NaN;
            supportUpperKOverKp9999(timeIndex) = NaN;
        else
            supportBinCount9999(timeIndex) = relativeLast;
            lastMode = firstMode+relativeLast-1;
            supportUpperKOverKp9999(timeIndex) = lastMode*dk/kp;
        end
    end

    timeOverTp = (tInit+steps.*dt)./Tp;
    caseTime{caseIndex} = table(repmat(akp,nStep,1),steps,timeOverTp, ...
        focusEnvelope,globalEnvelope,globalEnvelopeX, ...
        eta1EnergyBelow4,eta1EnergyAbove4,eta2NormAll,eta2NormBelow5, ...
        eta2NormAbove5,eta2NormBand5to7,eta2NormBand55to65, ...
        supportBinCount9999,supportUpperKOverKp9999, ...
        'VariableNames', {'Akp','step','timeOverTp','focusEnvelope', ...
        'globalEnvelope','globalEnvelopeX','eta1EnergyBelow4', ...
        'eta1EnergyAbove4','eta2NormAll','eta2NormBelow5', ...
        'eta2NormAbove5','eta2NormBand5to7','eta2NormBand55to65', ...
        'supportBinCount9999','supportUpperKOverKp9999'});

    [~,focusMaxIndex] = max(focusEnvelope);
    [~,globalMaxIndex] = max(globalEnvelope);
    selectionRows{caseIndex} = table(akp,1200,steps(focusMaxIndex), ...
        timeOverTp(focusMaxIndex),steps(globalMaxIndex), ...
        timeOverTp(globalMaxIndex),focusEnvelope(focusMaxIndex), ...
        globalEnvelope(globalMaxIndex),globalEnvelopeX(globalMaxIndex), ...
        supportBinCount9999(focusMaxIndex), ...
        supportUpperKOverKp9999(focusMaxIndex), ...
        'VariableNames', {'Akp','linearFocusStep','focusEnvelopeMaxStep', ...
        'focusEnvelopeMaxTimeOverTp','globalEnvelopeMaxStep', ...
        'globalEnvelopeMaxTimeOverTp','focusEnvelopeMaximum', ...
        'globalEnvelopeMaximum','globalEnvelopeMaximumX', ...
        'focusMaxSupportBinCount9999','focusMaxSupportUpperKOverKp9999'});

    selectedSteps = [1200,steps(focusMaxIndex)];
    for definitionIndex=1:2
        [x,etaPhase] = read_four_phase_eta( ...
            dataRoot,akp,selectedSteps(definitionIndex),phaseDeg);
        [etaPhaseGate,~] = remove_nyquist(etaPhase-mean(etaPhase,1));
        etaSector = separate_four_phase(etaPhaseGate);
        N = numel(x); dx = mean(diff(x)); dk = 2*pi/(N*dx);
        k = (0:N/2).'.*dk;
        eta2Amp = 2.*fft(etaSector(:,2))./N;
        eta2Amp = eta2Amp(1:N/2+1);
        eta2Amp([1,end]) = 0;
        snapshotCache{caseIndex,definitionIndex} = struct( ...
            'k',k,'amplitude',eta2Amp,'step',selectedSteps(definitionIndex));
    end
end

timeTable = vertcat(caseTime{:});
selection = vertcat(selectionRows{:});
writetable(timeTable,fullfile(outputDir,'time_envelope_frequency_audit.csv'));
writetable(selection,fullfile(outputDir,'selected_focus_times.csv'));

definitions = ["linear_focus","focus_envelope_max"];
bandRowCells = cell(2*numel(akpValues),1);
slopeRows = zeros(2,4);
bandRowIndex = 0;
for definitionIndex=1:2
    normsMain = zeros(numel(akpValues),1);
    normsAbove5 = zeros(numel(akpValues),1);
    norms5to7 = zeros(numel(akpValues),1);
    norms55to65 = zeros(numel(akpValues),1);
    for caseIndex=1:numel(akpValues)
        s = snapshotCache{caseIndex,definitionIndex};
        q = s.k./kp; e = abs(s.amplitude).^2;
        normsMain(caseIndex) = sqrt(sum(e(q>=1 & q<=4)));
        normsAbove5(caseIndex) = sqrt(sum(e(q>5)));
        norms5to7(caseIndex) = sqrt(sum(e(q>=5 & q<=7)));
        norms55to65(caseIndex) = sqrt(sum(e(q>=5.5 & q<=6.5)));
        bandRowIndex = bandRowIndex+1;
        bandRowCells{bandRowIndex} = table(definitions(definitionIndex), ...
            akpValues(caseIndex),s.step,normsMain(caseIndex), ...
            normsAbove5(caseIndex),norms5to7(caseIndex), ...
            norms55to65(caseIndex), ...
            'VariableNames', {'timeDefinition','Akp','step','normBand1to4', ...
            'normAbove5','normBand5to7','normBand55to65'});
    end
    slopeMain = polyfit(log(akpValues),log(normsMain.'),1);
    slopeAbove5 = polyfit(log(akpValues),log(normsAbove5.'),1);
    slope5to7 = polyfit(log(akpValues),log(norms5to7.'),1);
    slope55to65 = polyfit(log(akpValues),log(norms55to65.'),1);
    slopeRows(definitionIndex,:) = [slopeMain(1),slopeAbove5(1), ...
        slope5to7(1),slope55to65(1)];
end
bandRows = vertcat(bandRowCells{:});
writetable(bandRows,fullfile(outputDir,'phase2_high_k_band_norms.csv'));
slopeTable = table(definitions.',slopeRows(:,1),slopeRows(:,2), ...
    slopeRows(:,3),slopeRows(:,4), ...
    'VariableNames', {'timeDefinition','slopeBand1to4','slopeAbove5', ...
    'slopeBand5to7','slopeBand55to65'});
writetable(slopeTable,fullfile(outputDir,'phase2_amplitude_scaling_slopes.csv'));

plot_time_envelopes(caseTime,selection,akpValues,outputDir);
plot_phase2_spectra(snapshotCache,akpValues,kp,outputDir);
plot_phase2_scaling(bandRows,slopeTable,akpValues,outputDir);

disp(selection);
disp(slopeTable);
fprintf('Outputs: %s\n',outputDir);

function [x,etaPhase] = read_four_phase_eta(dataRoot,akp,step,phaseDeg)
etaPhase = [];
for phaseIndex=1:numel(phaseDeg)
    caseDir = sprintf( ...
        'T_init-40_Tp_Alpha_8.0_Akp_%03d_kd5.0_phi_%d_vwa45', ...
        round(100*akp),phaseDeg(phaseIndex));
    path = fullfile(dataRoot,caseDir,sprintf('EP_%05d.bin',step));
    [xRaw,etaRaw] = read_ow3d_eta(path);
    unique = 2:(numel(xRaw)-2);
    xThis = xRaw(unique);
    etaPhase(:,phaseIndex) = etaRaw(unique); %#ok<AGROW>
end
x = xThis(:);
end

function [x,eta] = read_ow3d_eta(path)
fid = fopen(path,'r','ieee-le');
assert(fid>=0,'time_audit:open','Could not open %s.',path);
cleanup = onCleanup(@() fclose(fid));
record1 = fread(fid,1,'int32');
nx = fread(fid,1,'int32'); ny = fread(fid,1,'int32');
assert(ny==1,'time_audit:ny','Expected Ny=1.');
assert(fread(fid,1,'int32')==record1,'time_audit:record1','Bad record 1.');
record2 = fread(fid,1,'int32');
x = fread(fid,[nx,ny],'float64');
fread(fid,[nx,ny],'float64');
assert(fread(fid,1,'int32')==record2,'time_audit:record2','Bad record 2.');
record3 = fread(fid,1,'int32');
eta = fread(fid,[nx,ny],'float64');
fread(fid,[nx,ny],'float64');
assert(fread(fid,1,'int32')==record3,'time_audit:record3','Bad record 3.');
end

function sector = separate_four_phase(phaseFields)
coef = [
    0.25 0 -0.25 0 0 -0.25 0 0.25
    0.25 -0.25 0.25 -0.25 0 0 0 0
    0.25 0 -0.25 0 0 0.25 0 -0.25
    0.25 0.25 0.25 0.25 0 0 0 0];
sector = [phaseFields,-imag(hilbert(phaseFields))]*coef.';
end

function [clean,nyquist] = remove_nyquist(fields)
N = size(fields,1);
coeff = fft(fields,[],1)/N;
nyquist = coeff(N/2+1,:);
coeff(N/2+1,:) = 0;
clean = real(ifft(coeff*N,[],1));
end

function plot_time_envelopes(caseTime,selection,akpValues,outputDir)
fig = figure('Color','w','Position',[70 50 1450 950]);
tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
for caseIndex=1:numel(akpValues)
    t = caseTime{caseIndex};
    nexttile;
    plot(t.timeOverTp,t.focusEnvelope,'Color',[0.05 0.25 0.80], ...
        'LineWidth',1.4); hold on;
    plot(t.timeOverTp,t.globalEnvelope,'--','Color',[0.82 0.12 0.12], ...
        'LineWidth',1.3);
    xline(0,'k:','linear focus','HandleVisibility','off');
    xline(selection.focusEnvelopeMaxTimeOverTp(caseIndex),'Color', ...
        [0.05 0.25 0.80],'LineStyle',':','HandleVisibility','off');
    grid on; box on; xlim([min(t.timeOverTp),max(t.timeOverTp)]);
    ylabel('phase-1 envelope (m)');
    title(sprintf('Ak_p=%.2f; focus maximum at step %d (t/T_p=%.3f)', ...
        akpValues(caseIndex),selection.focusEnvelopeMaxStep(caseIndex), ...
        selection.focusEnvelopeMaxTimeOverTp(caseIndex)));
    if caseIndex==1
        legend('at design focus','spatial maximum','Location','best');
    end
    if caseIndex==numel(akpValues), xlabel('time relative to linear focus, t/T_p'); end
end
exportgraphics(fig,fullfile(outputDir,'phase1_envelope_time_scan.png'), ...
    'Resolution',220);
close(fig);
end

function plot_phase2_spectra(cache,akpValues,kp,outputDir)
fig = figure('Color','w','Position',[70 50 1500 1000]);
tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
for caseIndex=1:numel(akpValues)
    linear = cache{caseIndex,1}; peak = cache{caseIndex,2};
    mask = linear.k>0 & linear.k/kp<=10;
    amplitudePeak = max(abs(linear.amplitude(mask)));
    nexttile;
    semilogy(linear.k(mask)/kp,abs(linear.amplitude(mask)),'k', ...
        'LineWidth',1.45); hold on;
    semilogy(peak.k(mask)/kp,abs(peak.amplitude(mask)),'--', ...
        'Color',[0.82 0.12 0.12],'LineWidth',1.35);
    xline(5,'k:','HandleVisibility','off');
    xline(6,'Color',[0.52 0.18 0.70],'LineStyle',':','HandleVisibility','off');
    grid on; box on; xlim([0 10]);
    ylim([max(amplitudePeak*1e-7,realmin),amplitudePeak*2]);
    ylabel('|eta_2(k)| (m)');
    title(sprintf('Ak_p=%.2f; phase-2 includes phase orders 2 mod 4', ...
        akpValues(caseIndex)));
    if caseIndex==1
        legend(sprintf('linear focus, step %d',linear.step), ...
            sprintf('focus-envelope max, step %d',peak.step),'Location','best');
    end
    if caseIndex==numel(akpValues), xlabel('k/k_p'); end
end
exportgraphics(fig,fullfile(outputDir,'phase2_spectra_time_comparison.png'), ...
    'Resolution',220);
close(fig);
end

function plot_phase2_scaling(bandRows,slopeTable,akpValues,outputDir)
fig = figure('Color','w','Position',[80 80 1300 650]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
definitions = unique(bandRows.timeDefinition,'stable');
for definitionIndex=1:2
    mask = bandRows.timeDefinition==definitions(definitionIndex);
    nexttile;
    loglog(akpValues,bandRows.normBand1to4(mask),'o-', ...
        'Color',[0.05 0.25 0.80],'LineWidth',1.4,'MarkerSize',7); hold on;
    loglog(akpValues,bandRows.normBand5to7(mask),'s--', ...
        'Color',[0.82 0.12 0.12],'LineWidth',1.4,'MarkerSize',7);
    loglog(akpValues,bandRows.normBand55to65(mask),'^-.', ...
        'Color',[0.52 0.18 0.70],'LineWidth',1.4,'MarkerSize',7);
    grid on; box on; xlabel('Ak_p'); ylabel('spectral L2 norm (m)');
    title(sprintf('%s: slopes %.2f, %.2f, %.2f', ...
        strrep(definitions(definitionIndex),'_',' '), ...
        slopeTable.slopeBand1to4(definitionIndex), ...
        slopeTable.slopeBand5to7(definitionIndex), ...
        slopeTable.slopeBand55to65(definitionIndex)));
    legend('1<=k/k_p<=4','5<=k/k_p<=7','5.5<=k/k_p<=6.5', ...
        'Location','best');
end
exportgraphics(fig,fullfile(outputDir,'phase2_band_scaling.png'), ...
    'Resolution',220);
close(fig);
end
