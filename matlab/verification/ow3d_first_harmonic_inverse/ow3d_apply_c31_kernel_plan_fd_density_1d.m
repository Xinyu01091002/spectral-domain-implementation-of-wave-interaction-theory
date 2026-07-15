function [c31, parts] = ...
    ow3d_apply_c31_kernel_plan_fd_density_1d(plan, c)
%OW3D_APPLY_C31_KERNEL_PLAN_FD_DENSITY_1D Contract a cached C31 plan.

c = c(:);
assert(numel(c) == plan.N && all(isfinite(c)), ...
    'ow3d_c31_apply:shape', 'c must match the cached plan.');
actionDensity = abs(c).^2 ./ plan.dk;
diagonal = c .* (plan.diagonalPvMatrix * actionDensity);
offdiagonal = complex(zeros(plan.N, 1));
offsets = plan.offdiagonal.targetOffsets;
iIndex = plan.offdiagonal.i;
jIndex = plan.offdiagonal.j;
lIndex = plan.offdiagonal.l;
kernel = plan.offdiagonal.etaKernel;
for targetIndex = 1:plan.N
    range = offsets(targetIndex):(offsets(targetIndex+1)-1);
    if ~isempty(range)
        offdiagonal(targetIndex) = sum(kernel(range) .* ...
            c(iIndex(range)) .* c(jIndex(range)) .* conj(c(lIndex(range))));
    end
end
c31 = diagonal + offdiagonal;
parts.diagonal = diagonal;
parts.offdiagonal = offdiagonal;
parts.actionDensity = actionDensity;
end
