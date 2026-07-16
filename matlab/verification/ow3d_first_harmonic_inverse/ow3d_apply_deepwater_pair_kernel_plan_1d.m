function result = ow3d_apply_deepwater_pair_kernel_plan_1d(plan, c)
%OW3D_APPLY_DEEPWATER_PAIR_KERNEL_PLAN_1D Contract a cached cubic pair map.
%   RESULT.eta3 and RESULT.phiS3 are one-sided complex physical amplitudes
%   on positive modes 1:plan.maxPositiveTargetMode.  No IFFT is used.

c = c(:);
assert(numel(c) == numel(plan.primaryK), ...
    'ow3d_pair_apply:shape', ...
    'c must have one entry for every planned primary mode.');
assert(all(isfinite(c)), ...
    'ow3d_pair_apply:nonfiniteAmplitude', ...
    'c contains a nonfinite amplitude.');

i = double(plan.i);
j = double(plan.j);
l = double(plan.l);
amplitude = c(i).*c(j).*conj(c(l));
etaContribution = plan.etaKernel.*amplitude;
phiContribution = (-1i.*plan.phiSKernel).*amplitude;

% The reference reconstruction evaluates real(ifft(spec)).  A coefficient
% v deposited at negative mode -m therefore contributes conj(v) to the
% one-sided physical amplitude at positive mode m.
negativeTarget = plan.signedTargetMode < 0;
etaContribution(negativeTarget) = conj(etaContribution(negativeTarget));
phiContribution(negativeTarget) = conj(phiContribution(negativeTarget));
target = abs(double(plan.signedTargetMode));
count = double(plan.maxPositiveTargetMode);

result.eta3 = accumarray(target, etaContribution, [count, 1], @sum, 0);
result.phiS3 = accumarray(target, phiContribution, [count, 1], @sum, 0);
omega = sqrt(plan.g.*((1:count).'.*plan.dk));
result.phiNormalized3 = 1i.*omega./plan.g.*result.phiS3;
result.k = (1:count).'.*plan.dk;
result.mode = (1:count).';
end
