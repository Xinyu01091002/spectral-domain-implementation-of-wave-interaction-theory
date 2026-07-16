function run_ow3d_deepwater_pair_synthetic_gate
%RUN_OW3D_DEEPWATER_PAIR_SYNTHETIC_GATE Known-c pair inverse round trip.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(fileparts(scriptDir));
run(fullfile(matlabDir, 'setup_paths.m'));
addpath(scriptDir);

g = 9.81;
Lx = 23061;
dk = 2*pi/Lx;
mode = (82:89).';
k = mode.*dk;
envelope = exp(-0.5.*(((1:numel(mode)).'-4.7)./2.0).^2);
phase = 0.23.*((1:numel(mode)).'-1)-0.06.*((1:numel(mode)).'-4).^2;
cKnown = 2.4.*envelope.*exp(1i.*phase);

buildClock = tic;
plan = ow3d_build_deepwater_pair_kernel_plan_1d(k, dk, g);
buildSeconds = toc(buildClock);
forward = ow3d_apply_deepwater_pair_kernel_plan_1d(plan, cKnown);
target = double(plan.primaryMode);
omega = sqrt(g.*k);
yEta = cKnown+forward.eta3(target);
yPhiS = -1i.*g./omega.*cKnown+forward.phiS3(target);

cfg = struct('omega',omega,'propagationSign',-1, ...
    'jointWeights',[0.5,0.5],'tolerance',1e-12, ...
    'maxIterations',80,'damping',1);
inverse = ow3d_inverse_deepwater_surface_pair_1d( ...
    yEta,yPhiS,plan,cfg);

methods = ["eta_only";"phiS_only";"joint_fixed_weight"];
solutions = {inverse.etaOnly;inverse.phiOnly;inverse.joint};
knownRecovery = zeros(3,1);
etaResidual = zeros(3,1);
phiResidual = zeros(3,1);
pairResidual = zeros(3,1);
iterations = zeros(3,1);
for q = 1:3
    knownRecovery(q) = norm(solutions{q}.c-cKnown)./norm(cKnown);
    etaResidual(q) = solutions{q}.etaResidual;
    phiResidual(q) = solutions{q}.phiNormalizedResidual;
    pairResidual(q) = solutions{q}.pairResidual;
    iterations(q) = solutions{q}.iterations;
end
assert(max(knownRecovery) < 2e-11, ...
    'ow3d_pair_synthetic:recovery', ...
    'A synthetic pair inverse did not recover the known primary.');

outputDir = fullfile(scriptDir,'outputs','deepwater_pair_synthetic_gate');
if ~isfolder(outputDir)
    mkdir(outputDir);
end
summary = table(methods,knownRecovery,etaResidual,phiResidual, ...
    pairResidual,iterations,repmat(buildSeconds,3,1), ...
    'VariableNames', {'method','knownCRelativeError','etaResidual', ...
    'phiNormalizedResidual','pairResidual','iterations', ...
    'kernelPlanBuildSeconds'});
writetable(summary,fullfile(outputDir,'synthetic_pair_inverse_metrics.csv'));
writetable(inverse.etaOnly.trace, ...
    fullfile(outputDir,'eta_only_inverse_trace.csv'));
writetable(inverse.phiOnly.trace, ...
    fullfile(outputDir,'phi_only_inverse_trace.csv'));
writetable(inverse.joint.trace, ...
    fullfile(outputDir,'joint_inverse_trace.csv'));

fprintf('PASS: synthetic deep-water eta/phiS pair inverse gate\n');
fprintf('  kernel plan build %.3f s, retained triples %d\n', ...
    buildSeconds,plan.retainedOrderedTripleCount);
disp(summary);
end
