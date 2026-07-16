function result = ow3d_inverse_deepwater_surface_pair_1d( ...
    yEta, yPhiS, plan, cfg)
%OW3D_INVERSE_DEEPWATER_SURFACE_PAIR_1D Cubic surface-pair inverse gates.
%   Runs eta-only, phiS-only, and fixed-weight joint Picard inverses from
%   the same observed phase-one pair.  The potential is normalized into
%   eta units using the supplied omega vector, so no data-derived scaling
%   is fitted.  K=0 is outside the plan by construction.
%
%   The joint iteration is the symmetric truncated-map inverse
%
%     c+ = w_eta (y_eta-E31[c]) + w_phi (y_phi_norm-Q31[c]),
%
%   with fixed weights that sum to one.  On inconsistent external data it
%   is a transparent pair compromise, not an exact nonlinear least-squares
%   solve; eta and phi residuals are always reported separately.

if nargin < 4
    cfg = struct;
end
cfg = apply_defaults(cfg,plan);

yEta = complex(yEta(:));
yPhiS = complex(yPhiS(:));
omega = cfg.omega(:);
N = numel(plan.primaryK);
assert(numel(yEta) == N && numel(yPhiS) == N && numel(omega) == N, ...
    'ow3d_pair_inverse:shape', ...
    'Observed fields and omega must match the primary plan size.');
assert(all(isfinite(yEta)) && all(isfinite(yPhiS)) && ...
    all(isfinite(omega) & omega > 0), ...
    'ow3d_pair_inverse:nonfinite', ...
    'Observed fields and omega must be finite, with omega positive.');
assert(ismember(cfg.propagationSign, [-1, 1]), ...
    'ow3d_pair_inverse:sign', 'propagationSign must be -1 or +1.');
assert(all(cfg.jointWeights >= 0) && sum(cfg.jointWeights) > 0, ...
    'ow3d_pair_inverse:weights', ...
    'jointWeights must be nonnegative with positive sum.');
assert(cfg.tolerance > 0 && cfg.maxIterations >= 1 && ...
    cfg.maxIterations == round(cfg.maxIterations), ...
    'ow3d_pair_inverse:iteration', ...
    'Use a positive tolerance and positive integer maxIterations.');
assert(cfg.damping > 0 && cfg.damping <= 1, ...
    'ow3d_pair_inverse:damping', 'damping must lie in (0,1].');

normalizer = -cfg.propagationSign.*1i.*omega./plan.g;
yPhiNormalized = normalizer.*yPhiS;
weights = cfg.jointWeights./sum(cfg.jointWeights);

result.etaOnly = run_picard([1, 0], yEta, yPhiNormalized, ...
    normalizer, plan, cfg, "eta_only");
result.phiOnly = run_picard([0, 1], yEta, yPhiNormalized, ...
    normalizer, plan, cfg, "phiS_only");
result.joint = run_picard(weights, yEta, yPhiNormalized, ...
    normalizer, plan, cfg, "joint_fixed_weight");
result.yEta = yEta;
result.yPhiS = yPhiS;
result.yPhiNormalized = yPhiNormalized;
result.omega = omega;
result.propagationSign = cfg.propagationSign;
result.jointWeights = weights;
result.normalization = ...
    "y_phi_normalized=(-sign*i*omega/g)*y_phiS";
end

function cfg = apply_defaults(cfg,plan)
defaults = struct('omega',sqrt(plan.g.*plan.primaryK), ...
    'propagationSign',-1,'jointWeights',[0.5,0.5], ...
    'tolerance',1e-12,'maxIterations',80,'damping',1);
names = fieldnames(defaults);
for q = 1:numel(names)
    if ~isfield(cfg,names{q})
        cfg.(names{q}) = defaults.(names{q});
    end
end
end

function out = run_picard(weights, yEta, yPhi, normalizer, plan, cfg, label)
c = weights(1).*yEta+weights(2).*yPhi;
maxRows = cfg.maxIterations+1;
iteration = (0:cfg.maxIterations).';
fixedPointResidual = nan(maxRows,1);
etaResidual = nan(maxRows,1);
phiResidual = nan(maxRows,1);
pairResidual = nan(maxRows,1);
relativeUpdate = nan(maxRows,1);
contractionSeconds = nan(maxRows,1);

for step = 0:cfg.maxIterations
    contractionClock = tic;
    [etaMapped, phiMapped, eta3, phi3] = ...
        mapped_pair(c, normalizer, plan);
    contractionSeconds(step+1) = toc(contractionClock);
    etaDifference = etaMapped-yEta;
    phiDifference = phiMapped-yPhi;
    etaResidual(step+1) = norm(etaDifference)./max(norm(yEta),eps);
    phiResidual(step+1) = norm(phiDifference)./max(norm(yPhi),eps);
    pairResidual(step+1) = sqrt( ...
        (norm(etaDifference).^2+norm(phiDifference).^2)./...
        max(norm(yEta).^2+norm(yPhi).^2,eps));
    candidateEta = yEta-eta3;
    candidatePhi = yPhi-phi3;
    candidate = weights(1).*candidateEta+weights(2).*candidatePhi;
    fixedPointResidual(step+1) = ...
        norm(candidate-c)./max(norm(c),eps);
    if fixedPointResidual(step+1) <= cfg.tolerance
        used = 1:(step+1);
        out.c = c;
        out.trace = table(iteration(used),fixedPointResidual(used), ...
            etaResidual(used),phiResidual(used),pairResidual(used), ...
            relativeUpdate(used),contractionSeconds(used), ...
            'VariableNames', {'iteration','fixedPointResidual', ...
            'etaResidual','phiNormalizedResidual','pairResidual', ...
            'relativeUpdate','contractionSeconds'});
        out.iterations = step;
        out.etaResidual = etaResidual(step+1);
        out.phiNormalizedResidual = phiResidual(step+1);
        out.pairResidual = pairResidual(step+1);
        out.fixedPointResidual = fixedPointResidual(step+1);
        out.weights = weights;
        out.label = label;
        return;
    end
    updated = c+cfg.damping.*(candidate-c);
    relativeUpdate(step+1) = norm(updated-c)./max(norm(c),eps);
    c = updated;
end
error('ow3d_pair_inverse:picardFailure', ...
    '%s Picard failed after %d iterations; fixed residual %.3e.', ...
    label, cfg.maxIterations, fixedPointResidual(end));
end

function [etaMapped, phiMapped, eta3, phi3] = ...
    mapped_pair(c, normalizer, plan)
cubic = ow3d_apply_deepwater_pair_kernel_plan_1d(plan, c);
target = double(plan.primaryMode);
eta3 = cubic.eta3(target);
phi3 = normalizer.*cubic.phiS3(target);
etaMapped = c+eta3;
phiMapped = c+phi3;
end
