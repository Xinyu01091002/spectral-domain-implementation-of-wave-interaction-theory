function result = ow3d_inverse_c31_phi_fd_density_1d(yPhiS,plan,cfg)
%OW3D_INVERSE_C31_PHI_FD_DENSITY_1D Phi-only finite-depth C31 inverse.
%   Normalize the observed physical surface-potential first harmonic with
%   the finite-depth linear dispersion,
%       zPhi = i*omega0/g*yPhiS,
%   then solve
%       zPhi = c + i*omega0/g*C31phi[c]
%   by damped Picard iteration.  No eta observation is accepted or used.
%   The recovered c is subsequently forwarded through the complete eta
%   map for an independent surface-pair consistency check.

if nargin < 3
    cfg = struct;
end
cfg = apply_defaults(cfg);
yPhiS = complex(yPhiS(:));
assert(numel(yPhiS) == plan.N && all(isfinite(yPhiS)), ...
    'ow3d_c31_phi_inverse:shape', ...
    'yPhiS must match the cached plan.');
assert(plan.version >= 3 && isfield(plan,'phiDiagonalMatrix') && ...
    isfield(plan.offdiagonal,'phiSKernel'), ...
    'ow3d_c31_phi_inverse:planVersion', ...
    'Rebuild the plan with the complete finite-depth eta/phi builder.');
assert(cfg.tolerance > 0 && cfg.maxIterations >= 1 && ...
    cfg.maxIterations == round(cfg.maxIterations) && ...
    cfg.damping > 0 && cfg.damping <= 1, ...
    'ow3d_c31_phi_inverse:configuration', ...
    'Use positive tolerance/iterations and damping in (0,1].');

normalization = 1i.*plan.omega(:)./plan.g;
zPhi = normalization.*yPhiS;
[~,rawParts] = ow3d_apply_c31_kernel_plan_fd_density_1d(plan,zPhi);
normalizedPhi31AtRaw = normalization.*rawParts.phiS31;
oneStep = zPhi-normalizedPhi31AtRaw;
c = zPhi;
maximumRows = cfg.maxIterations+1;
iteration = (0:cfg.maxIterations).';
fixedPointResidual = nan(maximumRows,1);
definitionResidual = nan(maximumRows,1);
relativeUpdate = nan(maximumRows,1);
contractionSeconds = nan(maximumRows,1);

for step = 0:cfg.maxIterations
    contractionClock = tic;
    [eta31,parts] = ow3d_apply_c31_kernel_plan_fd_density_1d(plan,c);
    contractionSeconds(step+1) = toc(contractionClock);
    normalizedPhi31 = normalization.*parts.phiS31;
    candidate = zPhi-normalizedPhi31;
    fixedPointResidual(step+1) = ...
        norm(candidate-c)./max(norm(c),eps);
    definitionResidual(step+1) = ...
        norm(c+normalizedPhi31-zPhi)./max(norm(zPhi),eps);
    if fixedPointResidual(step+1) <= cfg.tolerance
        used = 1:(step+1);
        result.c = c;
        result.oneStepC = oneStep;
        result.normalizedObservedPhiS = zPhi;
        result.normalizedPhiS31 = normalizedPhi31;
        result.phiS31 = parts.phiS31;
        result.phiS1 = parts.phiS1;
        result.eta31 = eta31;
        result.eta1 = c+eta31;
        result.iterations = step;
        result.fixedPointResidual = fixedPointResidual(step+1);
        result.definitionResidual = definitionResidual(step+1);
        result.trace = table(iteration(used),fixedPointResidual(used), ...
            definitionResidual(used),relativeUpdate(used), ...
            contractionSeconds(used), ...
            'VariableNames', {'iteration','fixedPointResidual', ...
            'phiDefinitionResidual','relativeUpdate', ...
            'contractionSeconds'});
        result.method = "phi_only_normalized_complete_C31phi";
        result.etaPolicy = ...
            "independent_forward_only_not_used_by_inverse";
        result.linearNormalization = ...
            "i_times_omega0_finite_depth_over_g";
        result.nonlinearFrequencyPolicy = ...
            "encoded_in_C31phi_not_inserted_into_linear_normalization";
        return;
    end
    updated = c+cfg.damping.*(candidate-c);
    relativeUpdate(step+1) = norm(updated-c)./max(norm(c),eps);
    c = updated;
end
error('ow3d_c31_phi_inverse:picardFailure', ...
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
