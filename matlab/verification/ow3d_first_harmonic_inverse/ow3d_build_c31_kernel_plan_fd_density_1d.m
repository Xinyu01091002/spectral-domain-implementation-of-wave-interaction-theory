function plan = ow3d_build_c31_kernel_plan_fd_density_1d( ...
    k, supportBounds, g, h, kp)
%OW3D_BUILD_C31_KERNEL_PLAN_FD_DENSITY_1D Cache the projected C31 pair map.
%   The input nodes are uniform positive cell-centred action-density bins.
%   The eta map combines its analytic PV diagonal matrix with the
%   finite-depth ordered off-diagonal one-conjugate kernel.  The phiS map
%   uses the matching Janssen PV matrix, the report-59 rank-one primary
%   potential completion, and the ordered B2-B3 off-diagonal kernel.  Only
%   targets on the same primary support are retained.  The public
%   coefficient route treats (i,j,l) as ordered, so no i/j symmetry
%   assumption is made.  Continuous bins do not receive an A17 self atom.

k = k(:);
supportBounds = supportBounds(:).';
N = numel(k);
assert(N >= 3 && N <= double(intmax('uint16')), ...
    'ow3d_c31_plan:size', 'The plan requires 3<=N<=65535.');
assert(numel(supportBounds) == 2 && supportBounds(2) > supportBounds(1), ...
    'ow3d_c31_plan:support', 'supportBounds must be increasing.');
dk = diff(supportBounds) ./ N;
expected = supportBounds(1) + ((1:N).' - 0.5) .* dk;
assert(max(abs(k-expected)) <= 128*eps(max(1, max(abs(k)))), ...
    'ow3d_c31_plan:grid', 'k must be the support cell centres.');
assert(all(k > 0) && all(diff(k) > 0) && kp*h >= 0.6, ...
    'ow3d_c31_plan:scope', ...
    'Positive increasing k and the global kp*h>=0.6 gate are required.');

buildClock = tic;
fprintf('Building C31 PV diagonal matrix for N=%d ...\n', N);
[etaDiagonalMatrix, phiJanssenMatrix] = ...
    build_pv_diagonal_matrices(k, supportBounds, g, h);
[phiCompletionMatrix, phiCompletionTarget, phiCompletionAction] = ...
    build_phi_completion_matrix(k, dk, g, h);
phiDiagonalMatrix = phiJanssenMatrix+phiCompletionMatrix;
fprintf('Building compressed C31 off-diagonal kernel ...\n');

[allI, allJ] = ndgrid((1:N).', (1:N).');
allI = allI(:);
allJ = allJ(:);
counts = zeros(N, 1);
for targetIndex = 1:N
    allL = allI + allJ - targetIndex;
    valid = allL >= 1 & allL <= N & ...
        allL ~= allI & allL ~= allJ;
    counts(targetIndex) = nnz(valid);
end
offsets = [1; 1+cumsum(counts)];
entryCount = offsets(end)-1;
iIndex = zeros(entryCount, 1, 'uint16');
jIndex = zeros(entryCount, 1, 'uint16');
lIndex = zeros(entryCount, 1, 'uint16');
etaKernel = zeros(entryCount, 1);
phiSKernel = zeros(entryCount, 1);

for targetIndex = 1:N
    allL = allI + allJ - targetIndex;
    valid = allL >= 1 & allL <= N & ...
        allL ~= allI & allL ~= allJ;
    ii = allI(valid);
    jj = allJ(valid);
    ll = allL(valid);
    [etaValues, phiSValues] = offdiagonal_pair_kernel( ...
        k(targetIndex), k(ll), k(ii), k(jj), g, h);
    range = offsets(targetIndex):(offsets(targetIndex+1)-1);
    iIndex(range) = uint16(ii);
    jIndex(range) = uint16(jj);
    lIndex(range) = uint16(ll);
    etaKernel(range) = etaValues;
    phiSKernel(range) = phiSValues;
    if mod(targetIndex, 25) == 0 || targetIndex == N
        fprintf('  C31 target %d/%d\n', targetIndex, N);
    end
end
assert(all(isfinite(etaDiagonalMatrix), 'all') && ...
    all(isfinite(phiJanssenMatrix), 'all') && ...
    all(isfinite(phiCompletionMatrix), 'all') && ...
    all(isfinite(etaKernel)) && all(isfinite(phiSKernel)), ...
    'ow3d_c31_plan:nonfinite', ...
    'The cached C31 kernels contain Inf or NaN.');

plan.version = 3;
plan.k = k;
plan.supportBounds = supportBounds;
plan.dk = dk;
plan.g = g;
plan.h = h;
plan.kp = kp;
plan.N = N;
plan.omega = omega_fd(k,g,h);
plan.diagonalPvMatrix = etaDiagonalMatrix;
plan.etaDiagonalPvMatrix = etaDiagonalMatrix;
plan.phiJanssenPvMatrix = phiJanssenMatrix;
plan.phiCompletionTarget = phiCompletionTarget;
plan.phiCompletionAction = phiCompletionAction;
plan.phiCompletionMatrix = phiCompletionMatrix;
plan.phiDiagonalMatrix = phiDiagonalMatrix;
plan.offdiagonal.targetOffsets = offsets;
plan.offdiagonal.i = iIndex;
plan.offdiagonal.j = jIndex;
plan.offdiagonal.l = lIndex;
plan.offdiagonal.etaKernel = etaKernel;
plan.offdiagonal.phiSKernel = phiSKernel;
plan.offdiagonal.entryCount = entryCount;
plan.offdiagonal.targetPolicy = ...
    "same_primary_support_only_k_i_plus_k_j_minus_k_l";
plan.offdiagonal.ordering = "complete_ordered_i_j_l";
plan.inputSemantics = "continuous_action_density_bins";
plan.normalization = "abs_c_squared_equals_S_times_dk";
plan.zeroWavenumberPolicy = "excluded_mean_mode";
plan.phiCompletion = ...
    "report59_rank_one_periodic_zero_mean_zero_uniform_current";
plan.continuousSelfPolicy = "no_A17_Dirac_atom_self";
plan.buildSeconds = toc(buildClock);
fprintf('C31 plan built: %d ordered off-diagonal entries in %.3f s.\n', ...
    entryCount, plan.buildSeconds);
end

function [etaMatrix, phiSMatrix] = ...
    build_pv_diagonal_matrices(k, supportBounds, g, h)
N = numel(k);
dk = diff(supportBounds) ./ N;
etaMatrix = zeros(N);
phiSMatrix = zeros(N);
for targetIndex = 1:N
    target = k(targetIndex);
    laurent = janssen_finite_depth_action_outer_laurent_1d( ...
        target, g, h);
    etaResidue = 2 .* laurent.etaResidueOnePlacement;
    etaConstant = 2 .* laurent.etaFinitePartOnePlacement;
    phiSResidue = 2 .* laurent.phiSResidueOnePlacement;
    phiSConstant = 2 .* laurent.phiSFinitePartOnePlacement;
    other = [1:(targetIndex-1), (targetIndex+1):N];
    delta = k(other)-target;
    for node = other
        cross = janssen_finite_depth_action_cross_1d( ...
            target, k(node), g, h);
        etaMatrix(targetIndex, node) = 2 .* dk .* cross.gammaEta;
        phiSMatrix(targetIndex, node) = 2 .* dk .* cross.gammaPhiS;
    end
    logarithmicPv = log((supportBounds(2)-target) ./ ...
        (target-supportBounds(1)));
    etaMatrix(targetIndex, targetIndex) = ...
        dk .* (-etaResidue .* sum(1 ./ delta) + etaConstant) ...
        + etaResidue .* logarithmicPv;
    phiSMatrix(targetIndex, targetIndex) = ...
        dk .* (-phiSResidue .* sum(1 ./ delta) + phiSConstant) ...
        + phiSResidue .* logarithmicPv;
    if targetIndex == 1
        slopeIndices = 1:3;
        slopeWeights = [-3, 4, -1] ./ (2 .* dk);
    elseif targetIndex == N
        slopeIndices = (N-2):N;
        slopeWeights = [1, -4, 3] ./ (2 .* dk);
    else
        slopeIndices = [targetIndex-1, targetIndex+1];
        slopeWeights = [-1, 1] ./ (2 .* dk);
    end
    etaMatrix(targetIndex, slopeIndices) = ...
        etaMatrix(targetIndex, slopeIndices) + ...
        dk .* etaResidue .* slopeWeights;
    phiSMatrix(targetIndex, slopeIndices) = ...
        phiSMatrix(targetIndex, slopeIndices) + ...
        dk .* phiSResidue .* slopeWeights;
    if mod(targetIndex, 25) == 0 || targetIndex == N
        fprintf('  PV target %d/%d\n', targetIndex, N);
    end
end
end

function [matrix, targetFactor, actionFactor] = ...
    build_phi_completion_matrix(k, dk, g, h)
omega = omega_fd(k,g,h);
kh = k.*h;
q = k.*tanh(kh);
phaseSpeed = omega./k;
groupSpeed = g./(2.*omega) .* ...
    (tanh(kh)+kh.*sech(kh).^2);
meanKernel = -g./2 .* (2.*groupSpeed./phaseSpeed-0.5) ./ ...
    (g.*h-groupSpeed.^2);
dOmegaDh = g.*k.^2.*sech(kh).^2./(2.*omega);
targetFactor = dOmegaDh./q;
actionFactor = dk.*meanKernel;
matrix = targetFactor(:).*actionFactor(:).';
end

function [etaKernel, phiSKernel] = ...
    offdiagonal_pair_kernel(K, kL, kI, kJ, g, h)
b2 = b2_value(K, kL, kI, kJ, g, h);
b3 = b3_value(-K, kI, kJ, kL, g, h);
omegaTarget = omega_fd(K, g, h);
fTarget = sqrt(omegaTarget ./ (2 .* g));
hTarget = sqrt(g ./ (2 .* omegaTarget));
fProduct = sqrt(omega_fd(kI, g, h) ./ (2 .* g)) .* ...
    sqrt(omega_fd(kJ, g, h) ./ (2 .* g)) .* ...
    sqrt(omega_fd(kL, g, h) ./ (2 .* g));
etaKernel = fTarget .* (b2+b3) ./ (4 .* fProduct);
phiSKernel = hTarget .* (b2-b3) ./ (4 .* fProduct);
end

function value = b2_value(A, B, C, D, g, h)
value = ...
    a1(B,D,B-D,g,h) .* a1(C,A,C-A,g,h) ...
    - a1(D,B,D-B,g,h) .* a1(A,C,A-C,g,h) ...
    + a1(B,C,B-C,g,h) .* a1(D,A,D-A,g,h) ...
    - a1(C,B,C-B,g,h) .* a1(A,D,A-D,g,h) ...
    - a1(A+B,A,B,g,h) .* a1(C+D,C,D,g,h) ...
    + a3(-A-B,A,B,g,h) .* a3(-C-D,C,D,g,h);
end

function value = b3_value(A, B, C, D, g, h)
z3 = 2 .* ( ...
    vminus(A,D,A-D,g,h) .* a3(-B-C,B,C,g,h) ...
    - vminus(A+B,A,B,g,h) .* a1(D,C,D-C,g,h) ...
    - vminus(A+C,A,C,g,h) .* a1(D,B,D-B,g,h) ...
    + vminus(D,A,D-A,g,h) .* a1(B+C,B,C,g,h) ...
    - vplus(A,C,-A-C,g,h) .* a1(B,D,B-D,g,h) ...
    - vplus(-A-B,A,B,g,h) .* a1(C,D,C-D,g,h));
w1 = w1_value(D, C, B, A, g, h);
denominator = omega_fd(A,g,h) + omega_fd(B,g,h) ...
    + omega_fd(C,g,h) - omega_fd(D,g,h);
value = -(z3 + 3 .* w1) ./ denominator;
end

function value = w1_value(A, B, C, D, g, h)
value = ( ...
    uvalue(B,C,-A,D,g,h) + uvalue(B,D,-A,C,g,h) ...
    + uvalue(C,D,-A,B,g,h) - uvalue(-A,B,C,D,g,h) ...
    - uvalue(-A,C,B,D,g,h) - uvalue(-A,D,B,C,g,h)) ./ 3;
end

function value = a1(A, B, C, g, h)
value = -vminus(A,B,C,g,h) ./ ...
    (omega_fd(A,g,h)-omega_fd(B,g,h)-omega_fd(C,g,h));
end

function value = a3(A, B, C, g, h)
value = -vplus(A,B,C,g,h) ./ ...
    (omega_fd(A,g,h)+omega_fd(B,g,h)+omega_fd(C,g,h));
end

function value = vminus(A, B, C, g, h)
wA = omega_fd(A,g,h); wB = omega_fd(B,g,h); wC = omega_fd(C,g,h);
qA = q_fd(A,h); qB = q_fd(B,h); qC = q_fd(C,h);
value = 1 ./ (4 .* sqrt(2)) .* ( ...
    (A.*B-qA.*qB) .* sqrt(g.*wC./(wA.*wB)) ...
    + (A.*C-qA.*qC) .* sqrt(g.*wB./(wA.*wC)) ...
    + (B.*C+qB.*qC) .* sqrt(g.*wA./(wB.*wC)));
end

function value = vplus(A, B, C, g, h)
wA = omega_fd(A,g,h); wB = omega_fd(B,g,h); wC = omega_fd(C,g,h);
qA = q_fd(A,h); qB = q_fd(B,h); qC = q_fd(C,h);
value = 1 ./ (4 .* sqrt(2)) .* ( ...
    (A.*B+qA.*qB) .* sqrt(g.*wC./(wA.*wB)) ...
    + (A.*C+qA.*qC) .* sqrt(g.*wB./(wA.*wC)) ...
    + (B.*C+qB.*qC) .* sqrt(g.*wA./(wB.*wC)));
end

function value = uvalue(A, B, C, D, g, h)
value = 1 ./ 16 .* sqrt(omega_fd(C,g,h).*omega_fd(D,g,h) ./ ...
    (omega_fd(A,g,h).*omega_fd(B,g,h))) .* ( ...
    2 .* (abs(A).^2 .* q_fd(B,h) + abs(B).^2 .* q_fd(A,h)) ...
    - q_fd(A,h).*q_fd(B,h) .* (q_fd(A+C,h)+q_fd(B+C,h) ...
    + q_fd(A+D,h)+q_fd(B+D,h)));
end

function value = omega_fd(k, g, h)
value = sqrt(g .* abs(k) .* tanh(abs(k).*h));
end

function value = q_fd(k, h)
value = abs(k) .* tanh(abs(k).*h);
end
