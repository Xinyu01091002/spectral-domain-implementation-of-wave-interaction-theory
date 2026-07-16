function result = ow3d_inverse_c31_eta_fd_density_1d(yEta,plan,cfg)
%OW3D_INVERSE_C31_ETA_FD_DENSITY_1D Eta-only finite-depth C31 inverse.
%   Solve yEta=c+C31eta[c] by damped Picard iteration on a cached
%   continuous-action-density plan.  No phiS observation is accepted or
%   used.  After convergence, the same c is forwarded through the complete
%   finite-depth phiS first-harmonic map for independent validation.

if nargin < 3
    cfg = struct;
end
cfg = apply_defaults(cfg);
yEta = complex(yEta(:));
assert(numel(yEta) == plan.N && all(isfinite(yEta)), ...
    'ow3d_c31_eta_inverse:shape', 'yEta must match the cached plan.');
assert(cfg.tolerance > 0 && cfg.maxIterations >= 1 && ...
    cfg.maxIterations == round(cfg.maxIterations) && ...
    cfg.damping > 0 && cfg.damping <= 1, ...
    'ow3d_c31_eta_inverse:configuration', ...
    'Use positive tolerance/iterations and damping in (0,1].');

[c31AtRaw,~] = ow3d_apply_c31_kernel_plan_fd_density_1d(plan,yEta);
oneStep = yEta-c31AtRaw;
c = yEta;
maximumRows = cfg.maxIterations+1;
iteration = (0:cfg.maxIterations).';
fixedPointResidual = nan(maximumRows,1);
definitionResidual = nan(maximumRows,1);
relativeUpdate = nan(maximumRows,1);
contractionSeconds = nan(maximumRows,1);

for step = 0:cfg.maxIterations
    contractionClock = tic;
    [c31,parts] = ow3d_apply_c31_kernel_plan_fd_density_1d(plan,c);
    contractionSeconds(step+1) = toc(contractionClock);
    candidate = yEta-c31;
    fixedPointResidual(step+1) = ...
        norm(candidate-c)./max(norm(c),eps);
    definitionResidual(step+1) = ...
        norm(c+c31-yEta)./max(norm(yEta),eps);
    if fixedPointResidual(step+1) <= cfg.tolerance
        used = 1:(step+1);
        result.c = c;
        result.oneStepC = oneStep;
        result.c31 = c31;
        result.phiS31 = parts.phiS31;
        result.phiS1 = parts.phiS1;
        result.linearPhiS = parts.linearPhiS;
        result.iterations = step;
        result.fixedPointResidual = fixedPointResidual(step+1);
        result.definitionResidual = definitionResidual(step+1);
        result.trace = table(iteration(used),fixedPointResidual(used), ...
            definitionResidual(used),relativeUpdate(used), ...
            contractionSeconds(used), ...
            'VariableNames', {'iteration','fixedPointResidual', ...
            'etaDefinitionResidual','relativeUpdate','contractionSeconds'});
        result.method = "eta_only_c_plus_C31eta";
        result.phiPolicy = "independent_forward_only_not_used_by_inverse";
        return;
    end
    updated = c+cfg.damping.*(candidate-c);
    relativeUpdate(step+1) = norm(updated-c)./max(norm(c),eps);
    c = updated;
end
error('ow3d_c31_eta_inverse:picardFailure', ...
    'Picard failed after %d iterations; fixed residual %.3e.', ...
    cfg.maxIterations,fixedPointResidual(end));
end

function cfg = apply_defaults(cfg)
defaults = struct('tolerance',1e-11,'maxIterations',100,'damping',1);
names = fieldnames(defaults);
for index = 1:numel(names)
    if ~isfield(cfg,names{index})
        cfg.(names{index}) = defaults.(names{index});
    end
end
end
