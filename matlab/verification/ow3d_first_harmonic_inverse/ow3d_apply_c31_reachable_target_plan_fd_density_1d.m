function c31 = ow3d_apply_c31_reachable_target_plan_fd_density_1d(plan,c)
%OW3D_APPLY_C31_REACHABLE_TARGET_PLAN_FD_DENSITY_1D Contract off-support plan.
c = c(:);
assert(numel(c)==plan.inputCount && all(isfinite(c)), ...
    'ow3d_c31_reachable_apply:shape','c must match the input plan.');
c31 = complex(zeros(plan.targetCount,1));
for targetIndex = 1:plan.targetCount
    range = plan.targetOffsets(targetIndex):(plan.targetOffsets(targetIndex+1)-1);
    if ~isempty(range)
        c31(targetIndex) = sum(plan.etaKernel(range).* ...
            c(plan.i(range)).*c(plan.j(range)).*conj(c(plan.l(range))));
    end
end
end
