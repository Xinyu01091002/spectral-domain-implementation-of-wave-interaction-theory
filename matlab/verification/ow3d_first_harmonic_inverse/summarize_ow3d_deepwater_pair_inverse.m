function summarize_ow3d_deepwater_pair_inverse
%SUMMARIZE_OW3D_DEEPWATER_PAIR_INVERSE Cross-steepness pair verdict.

scriptDir = fileparts(mfilename('fullpath'));
outputRoot = fullfile(scriptDir,'outputs');
summaryDir = fullfile(outputRoot,'deepwater_pair_inverse_summary');
if ~isfolder(summaryDir)
    mkdir(summaryDir);
end
akpList = [0.10;0.12;0.15;0.18];
pairTables = cell(numel(akpList),1);
forwardTables = cell(numel(akpList),1);
for q = 1:numel(akpList)
    tag = sprintf('%03d',round(100.*akpList(q)));
    pairPath = fullfile(outputRoot,sprintf( ...
        'deepwater_pair_inverse_alpha8_akp%s_kd5_step01200',tag), ...
        'phase1_pair_inverse_metrics.csv');
    forwardPath = fullfile(outputRoot,sprintf( ...
        'deepwater_pair_forward_alpha8_akp%s_kd5_step01200',tag), ...
        'eta_phi_superharmonic_metrics.csv');
    assert(isfile(pairPath) && isfile(forwardPath), ...
        'ow3d_pair_summary:missingCase', ...
        'Missing pair inverse or forward result for Akp=%.2f.',akpList(q));
    pairTables{q} = readtable(pairPath,'TextType','string');
    pairTables{q}.Akp(:) = akpList(q);
    forwardTables{q} = readtable(forwardPath,'TextType','string');
end
pairSummary = vertcat(pairTables{:});
forwardSummary = vertcat(forwardTables{:});
writetable(pairSummary,fullfile(summaryDir,'pair_inverse_summary.csv'));
writetable(forwardSummary,fullfile(summaryDir,'pair_forward_summary.csv'));

plot_pair_gate(pairSummary,akpList,summaryDir);
plot_forward_summary(forwardSummary,summaryDir);
write_key_table(forwardSummary,summaryDir);

fprintf('Deep-water eta/phiS pair inverse cross-steepness summary\n');
key = readtable(fullfile(summaryDir,'key_external_errors_percent.csv'), ...
    'TextType','string');
disp(key);
fprintf('Output: %s\n',summaryDir);
end

function plot_pair_gate(summary,akpList,outputDir)
raw = summary(summary.method == "raw_eta_primary",:);
etaOnly = summary(summary.method == "eta_only_inverse",:);
phiOnly = summary(summary.method == "phiS_only_inverse",:);
joint = summary(summary.method == "joint_equal_weight_inverse",:);
raw = sortrows(raw,'Akp');
etaOnly = sortrows(etaOnly,'Akp');
phiOnly = sortrows(phiOnly,'Akp');
joint = sortrows(joint,'Akp');

fig = figure('Color','w','Position',[70,70,1120,780]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
nexttile;
plot(akpList,100.*raw.cRelativeToRawPhiNormalized,'ko-', ...
    'LineWidth',1.3); hold on;
plot(akpList,100.*raw.modelPairDifferenceRelativeToEta,'s--', ...
    'LineWidth',1.2);
grid on; box on; xlabel('Ak_p'); ylabel('relative magnitude (%)');
title('Observed versus complete cubic pair difference');
legend({'observed normalized phi_1^S-eta_1','model P_{31}-E_{31}'}, ...
    'Location','northwest');
nexttile;
plot(akpList,raw.modelPairDifferenceCoherence,'o-', ...
    'LineWidth',1.3); hold on;
plot(akpList,raw.unfittedPairDifferenceResidual,'s--', ...
    'LineWidth',1.2);
grid on; box on; ylim([0,1.05]); xlabel('Ak_p');
title('No fitted scale');
legend({'complex coherence','unfitted residual'},'Location','best');
nexttile;
plot(akpList,100.*etaOnly.cRelativeToRawEta,'o-', ...
    'LineWidth',1.2); hold on;
plot(akpList,100.*phiOnly.cRelativeToRawEta,'s-', ...
    'LineWidth',1.2);
plot(akpList,100.*joint.cRelativeToRawEta,'d-', ...
    'LineWidth',1.2);
grid on; box on; xlabel('Ak_p'); ylabel('||c-raw eta_1||/||raw eta_1|| (%)');
title('Primary-coordinate displacement');
legend({'eta-only','phiS-only','joint equal'},'Location','northwest');
nexttile;
plot(akpList,100.*etaOnly.pairClosureResidual,'o-', ...
    'LineWidth',1.2); hold on;
plot(akpList,100.*phiOnly.pairClosureResidual,'s-', ...
    'LineWidth',1.2);
plot(akpList,100.*joint.pairClosureResidual,'d-', ...
    'LineWidth',1.2);
grid on; box on; xlabel('Ak_p'); ylabel('stacked pair residual (%)');
title('Joint reduces definition residual by compromise');
legend({'eta-only','phiS-only','joint equal'},'Location','best');
exportgraphics(fig,fullfile(outputDir,'pair_inverse_cross_steepness.png'), ...
    'Resolution',220);
close(fig);
end

function plot_forward_summary(summary,outputDir)
routes = ["raw_eta1";"finite_depth_C31_eta_inverse"; ...
    "deepwater_pair_eta_only";"deepwater_pair_phiS_only"; ...
    "deepwater_pair_joint_equal"];
labels = {'raw eta1','finite-depth C31 eta-only','deep pair eta-only', ...
    'deep pair phiS-only','deep pair joint equal'};
variables = ["eta","phiS","eta","phiS"];
orders = [2,2,3,3];
titles = {'eta_{22}','phi^S_{22}','eta_{33}','phi^S_{33}'};
colors = lines(numel(routes));
fig = figure('Color','w','Position',[60,70,1180,800]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for panel = 1:4
    nexttile; hold on;
    for r = 1:numel(routes)
        rows = summary(summary.route == routes(r) & ...
            summary.variable == variables(panel) & ...
            summary.phaseOrder == orders(panel),:);
        rows = sortrows(rows,'Akp');
        plot(rows.Akp,100.*rows.complexSpectrumRelativeL2,'o-', ...
            'Color',colors(r,:),'LineWidth',1.2,'MarkerSize',5);
    end
    grid on; box on; xlabel('Ak_p'); ylabel('complex spectrum relative L_2 (%)');
    title(titles{panel});
end
legend(labels,'Location','northwest');
exportgraphics(fig,fullfile(outputDir,'pair_forward_cross_steepness.png'), ...
    'Resolution',220);
close(fig);
end

function write_key_table(summary,outputDir)
routes = ["raw_eta1","finite_depth_C31_eta_inverse", ...
    "deepwater_pair_eta_only","deepwater_pair_phiS_only", ...
    "deepwater_pair_joint_equal"];
short = {'raw','fdC31','dwEta','dwPhi','joint'};
akpList = unique(summary.Akp);
rows = table('Size',[numel(akpList).*4,8], ...
    'VariableTypes', {'double','double','string','double','double', ...
    'double','double','double'}, ...
    'VariableNames', {'Akp','phaseOrder','variable','rawPercent', ...
    'fdC31Percent','dwEtaPercent','dwPhiPercent','jointPercent'});
row = 0;
for akp = akpList.'
    for order = 2:3
        for variable = ["eta","phiS"]
            row = row+1;
            rows.Akp(row,1) = akp;
            rows.phaseOrder(row,1) = order;
            rows.variable(row,1) = variable;
            for r = 1:numel(routes)
                selected = summary.Akp == akp & summary.phaseOrder == order & ...
                    summary.variable == variable & summary.route == routes(r);
                assert(nnz(selected) == 1, ...
                    'ow3d_pair_summary:keyRow', 'Expected one summary row.');
                rows.([short{r},'Percent'])(row,1) = ...
                    100.*summary.complexSpectrumRelativeL2(selected);
            end
        end
    end
end
writetable(rows,fullfile(outputDir,'key_external_errors_percent.csv'));
end
