function plan = ow3d_build_c31_reachable_target_plan_fd_density_1d( ...
    inputK, inputSupportBounds, targetK, g, h, kp)
%OW3D_BUILD_C31_REACHABLE_TARGET_PLAN_FD_DENSITY_1D Off-support C31 plan.
%   Inputs remain on the initialized positive-k primary support, while
%   targetK contains exact native Fourier bins outside that support that
%   are reachable through K=k_i+k_j-k_l. Diagonal/PV terms cannot land
%   outside the input support, so this plan contains off-diagonal terms only.

inputK = inputK(:);
targetK = targetK(:);
inputSupportBounds = inputSupportBounds(:).';
N = numel(inputK);
T = numel(targetK);
dk = diff(inputSupportBounds)./N;
expectedInput = inputSupportBounds(1) + ((1:N).'-0.5).*dk;
assert(max(abs(inputK-expectedInput)) <= 128*eps(max(1,max(abs(inputK)))), ...
    'ow3d_c31_reachable:grid', 'inputK must be uniform cell centres.');
inputModes = round(inputK./dk);
targetModes = round(targetK./dk);
assert(max(abs(inputK-inputModes.*dk)) < 2e-11 && ...
    max(abs(targetK-targetModes.*dk)) < 2e-11, ...
    'ow3d_c31_reachable:nativeBins', ...
    'Input and target wavenumbers must be exact common Fourier bins.');
assert(all(targetK > 0) && all(diff(targetK) > 0), ...
    'ow3d_c31_reachable:targets', 'targetK must be positive and increasing.');
assert(~any(ismember(targetModes,inputModes)), ...
    'ow3d_c31_reachable:overlap', ...
    'This off-support plan must not include input-support targets.');

buildClock = tic;
[allI,allJ] = ndgrid((1:N).',(1:N).');
allI = allI(:);
allJ = allJ(:);
inputFirstMode = inputModes(1);
counts = zeros(T,1);
for targetIndex = 1:T
    allL = allI+allJ+(inputFirstMode-1)-targetModes(targetIndex);
    valid = allL >= 1 & allL <= N & allL ~= allI & allL ~= allJ;
    counts(targetIndex) = nnz(valid);
end
offsets = [1;1+cumsum(counts)];
entryCount = offsets(end)-1;
iIndex = zeros(entryCount,1,'uint16');
jIndex = zeros(entryCount,1,'uint16');
lIndex = zeros(entryCount,1,'uint16');
etaKernel = zeros(entryCount,1);

fprintf('Building reachable off-support C31 plan: input N=%d, targets T=%d ...\n', ...
    N,T);
for targetIndex = 1:T
    allL = allI+allJ+(inputFirstMode-1)-targetModes(targetIndex);
    valid = allL >= 1 & allL <= N & allL ~= allI & allL ~= allJ;
    ii = allI(valid);
    jj = allJ(valid);
    ll = allL(valid);
    values = offdiagonal_eta_kernel( ...
        targetK(targetIndex),inputK(ll),inputK(ii),inputK(jj),g,h);
    range = offsets(targetIndex):(offsets(targetIndex+1)-1);
    iIndex(range) = uint16(ii);
    jIndex(range) = uint16(jj);
    lIndex(range) = uint16(ll);
    etaKernel(range) = values;
    if mod(targetIndex,25)==0 || targetIndex==T
        fprintf('  reachable C31 target %d/%d\n',targetIndex,T);
    end
end
assert(all(isfinite(etaKernel)), ...
    'ow3d_c31_reachable:nonfinite','Reachable target kernels contain Inf/NaN.');

plan.version = 1;
plan.inputK = inputK;
plan.inputSupportBounds = inputSupportBounds;
plan.targetK = targetK;
plan.inputModes = inputModes;
plan.targetModes = targetModes;
plan.dk = dk;
plan.g = g;
plan.h = h;
plan.kp = kp;
plan.inputCount = N;
plan.targetCount = T;
plan.targetOffsets = offsets;
plan.i = iIndex;
plan.j = jIndex;
plan.l = lIndex;
plan.etaKernel = etaKernel;
plan.entryCount = entryCount;
plan.targetPolicy = "all_positive_native_bins_reachable_by_ki_plus_kj_minus_kl_outside_input_support";
plan.buildSeconds = toc(buildClock);
fprintf('Reachable target plan built: %d entries in %.3f s.\n', ...
    entryCount,plan.buildSeconds);
end

function kernel = offdiagonal_eta_kernel(K,kL,kI,kJ,g,h)
b2 = b2_value(K,kL,kI,kJ,g,h);
b3 = b3_value(-K,kI,kJ,kL,g,h);
omegaTarget = omega_fd(K,g,h);
fTarget = sqrt(omegaTarget./(2.*g));
fProduct = sqrt(omega_fd(kI,g,h)./(2.*g)).* ...
    sqrt(omega_fd(kJ,g,h)./(2.*g)).* ...
    sqrt(omega_fd(kL,g,h)./(2.*g));
kernel = fTarget.*(b2+b3)./(4.*fProduct);
end

function value = b2_value(A,B,C,D,g,h)
value = a1(B,D,B-D,g,h).*a1(C,A,C-A,g,h) ...
    - a1(D,B,D-B,g,h).*a1(A,C,A-C,g,h) ...
    + a1(B,C,B-C,g,h).*a1(D,A,D-A,g,h) ...
    - a1(C,B,C-B,g,h).*a1(A,D,A-D,g,h) ...
    - a1(A+B,A,B,g,h).*a1(C+D,C,D,g,h) ...
    + a3(-A-B,A,B,g,h).*a3(-C-D,C,D,g,h);
end

function value = b3_value(A,B,C,D,g,h)
z3 = 2.*(vminus(A,D,A-D,g,h).*a3(-B-C,B,C,g,h) ...
    - vminus(A+B,A,B,g,h).*a1(D,C,D-C,g,h) ...
    - vminus(A+C,A,C,g,h).*a1(D,B,D-B,g,h) ...
    + vminus(D,A,D-A,g,h).*a1(B+C,B,C,g,h) ...
    - vplus(A,C,-A-C,g,h).*a1(B,D,B-D,g,h) ...
    - vplus(-A-B,A,B,g,h).*a1(C,D,C-D,g,h));
w1 = w1_value(D,C,B,A,g,h);
denominator = omega_fd(A,g,h)+omega_fd(B,g,h) ...
    + omega_fd(C,g,h)-omega_fd(D,g,h);
value = -(z3+3.*w1)./denominator;
end

function value = w1_value(A,B,C,D,g,h)
value = (uvalue(B,C,-A,D,g,h)+uvalue(B,D,-A,C,g,h) ...
    + uvalue(C,D,-A,B,g,h)-uvalue(-A,B,C,D,g,h) ...
    - uvalue(-A,C,B,D,g,h)-uvalue(-A,D,B,C,g,h))./3;
end

function value = a1(A,B,C,g,h)
value = -vminus(A,B,C,g,h)./(omega_fd(A,g,h)-omega_fd(B,g,h)-omega_fd(C,g,h));
end

function value = a3(A,B,C,g,h)
value = -vplus(A,B,C,g,h)./(omega_fd(A,g,h)+omega_fd(B,g,h)+omega_fd(C,g,h));
end

function value = vminus(A,B,C,g,h)
wA=omega_fd(A,g,h); wB=omega_fd(B,g,h); wC=omega_fd(C,g,h);
qA=q_fd(A,h); qB=q_fd(B,h); qC=q_fd(C,h);
value = 1./(4.*sqrt(2)).*((A.*B-qA.*qB).*sqrt(g.*wC./(wA.*wB)) ...
    +(A.*C-qA.*qC).*sqrt(g.*wB./(wA.*wC)) ...
    +(B.*C+qB.*qC).*sqrt(g.*wA./(wB.*wC)));
end

function value = vplus(A,B,C,g,h)
wA=omega_fd(A,g,h); wB=omega_fd(B,g,h); wC=omega_fd(C,g,h);
qA=q_fd(A,h); qB=q_fd(B,h); qC=q_fd(C,h);
value = 1./(4.*sqrt(2)).*((A.*B+qA.*qB).*sqrt(g.*wC./(wA.*wB)) ...
    +(A.*C+qA.*qC).*sqrt(g.*wB./(wA.*wC)) ...
    +(B.*C+qB.*qC).*sqrt(g.*wA./(wB.*wC)));
end

function value = uvalue(A,B,C,D,g,h)
value = 1./16.*sqrt(omega_fd(C,g,h).*omega_fd(D,g,h)./ ...
    (omega_fd(A,g,h).*omega_fd(B,g,h))).*( ...
    2.*(abs(A).^2.*q_fd(B,h)+abs(B).^2.*q_fd(A,h)) ...
    -q_fd(A,h).*q_fd(B,h).*(q_fd(A+C,h)+q_fd(B+C,h) ...
    +q_fd(A+D,h)+q_fd(B+D,h)));
end

function value = omega_fd(k,g,h)
value = sqrt(g.*abs(k).*tanh(abs(k).*h));
end

function value = q_fd(k,h)
value = abs(k).*tanh(abs(k).*h);
end
