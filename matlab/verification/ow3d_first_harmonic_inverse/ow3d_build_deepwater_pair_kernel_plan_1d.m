function plan = ow3d_build_deepwater_pair_kernel_plan_1d( ...
    primaryK, dk, g, targetPositiveModes)
%OW3D_BUILD_DEEPWATER_PAIR_KERNEL_PLAN_1D Cache the cubic eta/phiS pair map.
%   The plan is amplitude independent and evaluates the accepted
%   deep-water ordered Janssen formulas in vectorized i-slices.  Exact
%   diagonal/action collisions use their analytic continuous limits; all
%   other tuples use the regular B2+B3 and B2-B3 kernels.
%
%   TARGETPOSITIVEMODES optionally limits storage to signed targets whose
%   folded positive Fourier mode is requested.  This changes only the set
%   of cached outputs, not a kernel value.  K=0 remains excluded as the
%   mass/potential-gauge mode.

if nargin < 4
    targetPositiveModes = [];
end
primaryK = primaryK(:);
targetPositiveModes = targetPositiveModes(:);
assert(~isempty(primaryK) && all(isfinite(primaryK) & primaryK > 0), ...
    'ow3d_pair_plan:primaryK', ...
    'primaryK must contain finite positive wavenumbers.');
assert(isscalar(dk) && isfinite(dk) && dk > 0, ...
    'ow3d_pair_plan:dk', 'dk must be a finite positive scalar.');
assert(isscalar(g) && isfinite(g) && g > 0, ...
    'ow3d_pair_plan:g', 'g must be a finite positive scalar.');

primaryMode = round(primaryK./dk);
alignmentResidual = primaryK-primaryMode.*dk;
alignmentTolerance = 64.*eps(max(primaryK));
assert(max(abs(alignmentResidual)) <= alignmentTolerance, ...
    'ow3d_pair_plan:offGrid', ...
    'Every primary wavenumber must lie on an exact native Fourier bin.');
assert(numel(unique(primaryMode)) == numel(primaryMode), ...
    'ow3d_pair_plan:duplicateMode', ...
    'primaryK contains duplicate Fourier modes.');
if ~isempty(targetPositiveModes)
    assert(all(isfinite(targetPositiveModes) & targetPositiveModes > 0 & ...
        targetPositiveModes == round(targetPositiveModes)), ...
        'ow3d_pair_plan:targetModes', ...
        'targetPositiveModes must contain positive integer modes.');
    targetPositiveModes = unique(targetPositiveModes);
end

N = numel(primaryK);
[jGrid,lGrid] = ndgrid((1:N).',(1:N).');
jAll = jGrid(:);
lAll = lGrid(:);
maximumReachMode = 2.*max(primaryMode)-min(primaryMode);
targetAllowed = true(maximumReachMode+1,1);
if ~isempty(targetPositiveModes)
    targetAllowed(:) = false;
    assert(max(targetPositiveModes) <= maximumReachMode, ...
        'ow3d_pair_plan:targetReach', ...
        'A requested target mode lies outside the cubic reachable range.');
    targetAllowed(targetPositiveModes+1) = true;
end

storedPerI = zeros(N,1);
zeroPerI = zeros(N,1);
for i = 1:N
    signedTarget = primaryMode(i)+primaryMode(jAll)-primaryMode(lAll);
    zeroPerI(i) = nnz(signedTarget == 0);
    withinLookup = abs(signedTarget) <= maximumReachMode;
    keep = signedTarget ~= 0 & withinLookup;
    keep(keep) = targetAllowed(abs(signedTarget(keep))+1);
    storedPerI(i) = nnz(keep);
end
storedCount = sum(storedPerI);
assert(storedCount > 0, ...
    'ow3d_pair_plan:empty', 'No nonzero requested targets are reachable.');

if N <= intmax('uint16')
    indexConstructor = @uint16;
    indexStorage = "uint16";
else
    indexConstructor = @uint32;
    indexStorage = "uint32";
end
iStored = indexConstructor(zeros(storedCount,1));
jStored = indexConstructor(zeros(storedCount,1));
lStored = indexConstructor(zeros(storedCount,1));
signedTargetStored = int32(zeros(storedCount,1));
etaKernelStored = zeros(storedCount,1);
phiSKernelStored = zeros(storedCount,1);
omega = sqrt(g.*primaryK);

offset = 0;
for i = 1:N
    signedTarget = primaryMode(i)+primaryMode(jAll)-primaryMode(lAll);
    keep = signedTarget ~= 0 & abs(signedTarget) <= maximumReachMode;
    keep(keep) = targetAllowed(abs(signedTarget(keep))+1);
    j = jAll(keep);
    l = lAll(keep);
    targetMode = signedTarget(keep);
    targetK = targetMode.*dk;
    count = numel(j);
    etaKernel = zeros(count,1);
    phiSKernel = zeros(count,1);

    diagonal = l == i | l == j;
    if any(diagonal)
        carrier = j(diagonal);
        lEqualsJ = l(diagonal) == j(diagonal);
        carrier(lEqualsJ) = i;
        carrierK = primaryK(carrier);
        etaKernel(diagonal) = -carrierK.^2./8;
        phiSKernel(diagonal) = -carrierK.* ...
            (omega(carrier)+2.*omega(l(diagonal)))./8;
    end

    regular = ~diagonal;
    if any(regular)
        jr = j(regular);
        lr = l(regular);
        kr = targetK(regular);
        b2 = janssen_deepwater_b2_1d( ...
            kr,primaryK(lr),repmat(primaryK(i),numel(jr),1), ...
            primaryK(jr),g);
        b3 = janssen_deepwater_b3_1d( ...
            -kr,repmat(primaryK(i),numel(jr),1), ...
            primaryK(jr),primaryK(lr),g);
        omegaTarget = sqrt(g.*abs(kr));
        fTarget = sqrt(omegaTarget./(2.*g));
        hTarget = sqrt(g./(2.*omegaTarget));
        fProduct = sqrt(omega(i)./(2.*g)).* ...
            sqrt(omega(jr)./(2.*g)).*sqrt(omega(lr)./(2.*g));
        etaKernel(regular) = fTarget.*(b2.value+b3.value)./...
            (4.*fProduct);
        phiSKernel(regular) = hTarget.*(b2.value-b3.value)./...
            (4.*fProduct);
    end
    assert(all(isfinite(etaKernel)) && all(isfinite(phiSKernel)), ...
        'ow3d_pair_plan:nonfiniteKernel', ...
        'A vectorized ordered-triple kernel is nonfinite at i=%d.',i);

    rows = offset+(1:count);
    iStored(rows) = indexConstructor(repmat(i,count,1));
    jStored(rows) = indexConstructor(j);
    lStored(rows) = indexConstructor(l);
    signedTargetStored(rows) = int32(targetMode);
    etaKernelStored(rows) = etaKernel;
    phiSKernelStored(rows) = phiSKernel;
    offset = offset+count;
end
assert(offset == storedCount, ...
    'ow3d_pair_plan:count', 'Kernel-plan storage count changed unexpectedly.');

plan.primaryK = primaryK;
plan.primaryMode = primaryMode;
plan.dk = dk;
plan.g = g;
plan.i = iStored;
plan.j = jStored;
plan.l = lStored;
plan.signedTargetMode = signedTargetStored;
plan.etaKernel = etaKernelStored;
plan.phiSKernel = phiSKernelStored;
plan.maxPositiveTargetMode = max(abs(double(signedTargetStored)));
plan.orderedTripleCount = N.^3;
plan.referenceRetainedOrderedTripleCount = N.^3-sum(zeroPerI);
plan.retainedOrderedTripleCount = storedCount;
plan.omittedZeroCount = sum(zeroPerI);
plan.requestedPositiveTargetModes = targetPositiveModes;
plan.indexStorage = indexStorage;
plan.builder = "vectorized_i_slice_complete_deepwater_ordered_pair";
plan.normalization = "one_sided_complex_physical_amplitude";
plan.targetPolicy = "exact_native_bins_signed_then_real_field_fold";
plan.zeroModePolicy = "excluded_mass_and_potential_gauge_mode";
end
