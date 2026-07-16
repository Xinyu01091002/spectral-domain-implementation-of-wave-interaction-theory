function summarize_ow3d_fd_c31_eta_phi_coordinate_sweep
%SUMMARIZE_OW3D_FD_C31_ETA_PHI_COORDINATE_SWEEP Aggregate full-pair gates.

scriptDir = fileparts(mfilename('fullpath'));
outputRoot = fullfile(scriptDir,'outputs');
summaryDir = fullfile(outputRoot,'fd_c31_eta_phi_coordinate_summary');
if ~isfolder(summaryDir)
    mkdir(summaryDir);
end
requested = [ ...
    0.10,0;0.12,0;0.15,0;0.18,0;0.20,0; ...
    0.10,1200;0.12,1200;0.15,1200;0.18,1200;0.20,1200];
runTables = {};
coordinateTables = {};
phase1Tables = {};
superTables = {};
missingRows = cell(size(requested,1),1);
missingCount = 0;
for rowIndex = 1:size(requested,1)
    akp = requested(rowIndex,1);
    step = requested(rowIndex,2);
    caseDir = fullfile(outputRoot,sprintf( ...
        'fd_c31_eta_phi_coordinate_alpha8_akp%03d_kd5_step%05d', ...
        round(100.*akp),step));
    required = {'run_summary.csv','primary_coordinate_consistency_metrics.csv', ...
        'phase1_metrics.csv','superharmonic_metrics.csv'};
    present = cellfun(@(name) isfile(fullfile(caseDir,name)),required);
    if ~all(present)
        missingCount = missingCount+1;
        missingRows{missingCount} = table(akp,step,string(caseDir), ...
            strjoin(string(required(~present)),','), ...
            'VariableNames', {'Akp','step','caseDirectory','missingFiles'});
        continue;
    end
    run = readtable(fullfile(caseDir,required{1}), ...
        'TextType','string');
    coordinate = readtable(fullfile(caseDir,required{2}), ...
        'TextType','string');
    phase1 = readtable(fullfile(caseDir,required{3}), ...
        'TextType','string');
    super = readtable(fullfile(caseDir,required{4}), ...
        'TextType','string');
    run.Akp(:) = akp; run.step(:) = step;
    coordinate.Akp(:) = akp; coordinate.step(:) = step;
    phase1.Akp(:) = akp; phase1.step(:) = step;
    super.Akp(:) = akp; super.step(:) = step;
    runTables{end+1,1} = run; %#ok<AGROW>
    coordinateTables{end+1,1} = coordinate; %#ok<AGROW>
    phase1Tables{end+1,1} = phase1; %#ok<AGROW>
    superTables{end+1,1} = super; %#ok<AGROW>
end
assert(~isempty(runTables), ...
    'ow3d_pair_summary:noCases','No completed coordinate cases found.');
runAll = vertcat(runTables{:});
coordinateAll = vertcat(coordinateTables{:});
phase1All = vertcat(phase1Tables{:});
superAll = vertcat(superTables{:});
if missingCount == 0
    missing = table([],[],strings(0,1),strings(0,1), ...
        'VariableNames', {'Akp','step','caseDirectory','missingFiles'});
else
    missing = vertcat(missingRows{1:missingCount});
end
writetable(runAll,fullfile(summaryDir,'run_summary_all_cases.csv'));
writetable(coordinateAll,fullfile(summaryDir, ...
    'primary_coordinate_metrics_all_cases.csv'));
writetable(phase1All,fullfile(summaryDir,'phase1_metrics_all_cases.csv'));
writetable(superAll,fullfile(summaryDir, ...
    'superharmonic_metrics_all_cases.csv'));
writetable(missing,fullfile(summaryDir,'missing_cases.csv'));

improvement = build_improvement(superAll);
writetable(improvement,fullfile(summaryDir, ...
    'superharmonic_route_improvement.csv'));
plot_primary(runAll,phase1All,summaryDir);
plot_super(superAll,0,summaryDir,'initial');
plot_super(superAll,1200,summaryDir,'focus');

fprintf('Complete eta/phi coordinate sweep summary\n');
disp(runAll(:,{'Akp','step','cEtaPhiRelativeL2','cEtaPhiCoherence', ...
    'C31RelativeToC','etaInverseIterations','phiInverseIterations'}));
if missingCount > 0
    fprintf('Missing requested cases:\n');
    disp(missing);
end
fprintf('Output: %s\n',summaryDir);
end

function improvement = build_improvement(superAll)
rows = cell(height(superAll),1);
rowCount = 0;
steps = unique(superAll.step).';
for step = steps
    akpValues = unique(superAll.Akp(superAll.step==step)).';
    for akp = akpValues
        for order = [2,3]
            for variable = ["eta","phiS"]
                selection = superAll.step==step & superAll.Akp==akp & ...
                    superAll.phaseOrder==order & superAll.variable==variable;
                local = superAll(selection,:);
                raw = local.complexSpectrumRelativeL2( ...
                    local.route=="raw_eta1");
                etaRoute = local.complexSpectrumRelativeL2( ...
                    local.route=="eta_inverse_c");
                phiRoute = local.complexSpectrumRelativeL2( ...
                    local.route=="phi_inverse_c");
                if numel(raw)==1 && numel(etaRoute)==1 && numel(phiRoute)==1
                    rowCount = rowCount+1;
                    rows{rowCount} = table(akp,step,order,variable,raw, ...
                        etaRoute,phiRoute,100.*(raw-etaRoute)./raw, ...
                        100.*(raw-phiRoute)./raw, ...
                        'VariableNames', {'Akp','step','phaseOrder', ...
                        'variable','rawRelativeL2','etaInverseRelativeL2', ...
                        'phiInverseRelativeL2','etaInverseImprovementPercent', ...
                        'phiInverseImprovementPercent'});
                end
            end
        end
    end
end
improvement = vertcat(rows{1:rowCount});
end

function plot_primary(runAll,phase1All,summaryDir)
fig = figure('Color','w','Position',[60,70,1180,780]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
styles = {'o-','s--'};
steps = [0,1200];
labels = {'MF12-generated initial','evolved focus'};
nexttile;
for q = 1:2
    local = sortrows(runAll(runAll.step==steps(q),:),'Akp');
    plot(local.Akp,100.*local.cEtaPhiRelativeL2,styles{q}, ...
        'LineWidth',1.25); hold on;
end
grid on; box on; xlabel('Ak_p'); ylabel('||c_{eta}-c_{phi}||/||c_{eta}|| (%)');
title('Independent primary-coordinate consistency');
legend(labels,'Location','northwest');
nexttile;
for q = 1:2
    local = sortrows(runAll(runAll.step==steps(q),:),'Akp');
    semilogy(local.Akp,max(1-local.cEtaPhiCoherence,1e-16),styles{q}, ...
        'LineWidth',1.25); hold on;
end
grid on; box on; xlabel('Ak_p'); ylabel('1 - complex coherence');
title('Primary-coordinate coherence deficit');
nexttile;
for q = 1:2
    local = sortrows(runAll(runAll.step==steps(q),:),'Akp');
    plot(local.Akp,100.*local.C31RelativeToC,styles{q}, ...
        'LineWidth',1.25); hold on;
end
grid on; box on; xlabel('Ak_p'); ylabel('||C_{31}^{eta}||/||c_{eta}|| (%)');
title('Coordinate-correction size');
nexttile;
for q = 1:2
    step = steps(q);
    etaCross = phase1All(phase1All.step==step & ...
        phase1All.route=="phi_inverse_c" & phase1All.variable=="eta",:);
    phiCross = phase1All(phase1All.step==step & ...
        phase1All.route=="eta_inverse_c" & ...
        phase1All.variable=="normalized_phiS",:);
    etaCross = sortrows(etaCross,'Akp');
    phiCross = sortrows(phiCross,'Akp');
    plot(etaCross.Akp,100.*etaCross.complexSpectrumRelativeL2, ...
        styles{q},'LineWidth',1.2); hold on;
    plot(phiCross.Akp,100.*phiCross.complexSpectrumRelativeL2, ...
        styles{q},'LineWidth',1.2,'HandleVisibility','off');
end
grid on; box on; xlabel('Ak_p'); ylabel('cross-field relative L_2 (%)');
title('eta from c_{phi} and normalized phi from c_{eta}');
legend(labels,'Location','northwest');
exportgraphics(fig,fullfile(summaryDir, ...
    'primary_coordinate_consistency_sweep.png'),'Resolution',220);
close(fig);
end

function plot_super(superAll,step,summaryDir,suffix)
localStep = superAll(superAll.step==step,:);
if isempty(localStep)
    return;
end
fig = figure('Color','w','Position',[60,70,1180,780]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
routes = ["raw_eta1","eta_inverse_c","phi_inverse_c"];
labels = {'raw eta_1','c_{eta}','c_{phi}'};
styles = {'o-','s-','d--'};
panel = 0;
for order = [2,3]
    for variable = ["eta","phiS"]
        panel = panel+1;
        nexttile(panel);
        for q = 1:3
            selected = localStep.phaseOrder==order & ...
                localStep.variable==variable & localStep.route==routes(q);
            local = sortrows(localStep(selected,:),'Akp');
            plot(local.Akp,100.*local.complexSpectrumRelativeL2, ...
                styles{q},'LineWidth',1.2); hold on;
        end
        grid on; box on; xlabel('Ak_p'); ylabel('complex-spectrum L_2 (%)');
        title(sprintf('%s_{%d%d}, step %d',variable,order,order,step), ...
            'Interpreter','none');
        if panel==1
            legend(labels,'Location','northwest');
        end
    end
end
exportgraphics(fig,fullfile(summaryDir,sprintf( ...
    'superharmonic_%s_coordinate_routes.png',suffix)),'Resolution',220);
close(fig);
end
