function [c31, parts] = ...
    ow3d_apply_c31_kernel_plan_fd_density_1d(plan, c)
%OW3D_APPLY_C31_KERNEL_PLAN_FD_DENSITY_1D Contract a cached C31 pair plan.
%   The first output remains the eta C31 correction for compatibility.
%   PARTS.PHIS31 is the complete physical surface-potential coefficient,
%   including the finite-depth rank-one primary-potential completion.

c = c(:);
assert(numel(c) == plan.N && all(isfinite(c)), ...
    'ow3d_c31_apply:shape', 'c must match the cached plan.');
hasCompletePhiMap = plan.version >= 3 && ...
    isfield(plan,'phiDiagonalMatrix') && ...
    isfield(plan.offdiagonal,'phiSKernel');
actionDensity = abs(c).^2 ./ plan.dk;
etaDiagonal = c .* (plan.diagonalPvMatrix * actionDensity);
etaOffdiagonal = complex(zeros(plan.N, 1));
if hasCompletePhiMap
    phiSJanssenDiagonalAmplitude = ...
        c .* (plan.phiJanssenPvMatrix * actionDensity);
    phiSCompletionAmplitude = ...
        c .* (plan.phiCompletionMatrix * actionDensity);
    phiSDiagonalAmplitude = ...
        phiSJanssenDiagonalAmplitude+phiSCompletionAmplitude;
    phiSOffdiagonalAmplitude = complex(zeros(plan.N, 1));
end
offsets = plan.offdiagonal.targetOffsets;
iIndex = plan.offdiagonal.i;
jIndex = plan.offdiagonal.j;
lIndex = plan.offdiagonal.l;
etaKernel = plan.offdiagonal.etaKernel;
if hasCompletePhiMap
    phiSKernel = plan.offdiagonal.phiSKernel;
end
for targetIndex = 1:plan.N
    range = offsets(targetIndex):(offsets(targetIndex+1)-1);
    if ~isempty(range)
        amplitude = c(iIndex(range)) .* c(jIndex(range)) .* ...
            conj(c(lIndex(range)));
        etaOffdiagonal(targetIndex) = sum(etaKernel(range).*amplitude);
        if hasCompletePhiMap
            phiSOffdiagonalAmplitude(targetIndex) = ...
                sum(phiSKernel(range).*amplitude);
        end
    end
end
c31 = etaDiagonal+etaOffdiagonal;
parts.diagonal = etaDiagonal;
parts.offdiagonal = etaOffdiagonal;
parts.eta31 = c31;
parts.hasCompletePhiMap = hasCompletePhiMap;
if hasCompletePhiMap
    parts.phiSDiagonalAmplitude = phiSDiagonalAmplitude;
    parts.phiSJanssenDiagonalAmplitude = phiSJanssenDiagonalAmplitude;
    parts.phiSCompletionAmplitude = phiSCompletionAmplitude;
    parts.phiSOffdiagonalAmplitude = phiSOffdiagonalAmplitude;
    parts.phiS31WithoutCompletion = -1i.*( ...
        phiSJanssenDiagonalAmplitude+phiSOffdiagonalAmplitude);
    parts.phiSCompletion = -1i.*phiSCompletionAmplitude;
    parts.phiS31 = -1i.*( ...
        phiSDiagonalAmplitude+phiSOffdiagonalAmplitude);
    parts.linearPhiS = -1i.*plan.g./plan.omega.*c;
    parts.phiS1WithoutCompletion = ...
        parts.linearPhiS+parts.phiS31WithoutCompletion;
    parts.phiS1 = parts.linearPhiS+parts.phiS31;
end
parts.actionDensity = actionDensity;
end
