function [eta, phiS, x, family] = ...
    mf12_third_subharmonic_initial_family_1d(coeffs, Lx, Nx, H)
%MF12_THIRD_SUBHARMONIC_INITIAL_FAMILY_1D Finite-depth MF12 target family.
%   At t=0, reconstruct the complete one-dimensional MF12 third-order
%   difference-frequency sector while retaining one complex homogeneous
%   free-wave coefficient H_s per signed target branch:
%
%       eta_s = eta_s^MF12 + H_s,
%       psi_s = psi_s^MF12 + i*mu_h(K_s)*H_s,
%
%       omega_h(K) = sqrt(g*|K|*tanh(|K|*h)),
%       mu_h(K) = -omega_h(K)*coth(|K|*h)/|K|.
%
%   The returned FAMILY exposes the phase-locked MF12 particular pair, the
%   arbitrary homogeneous pair, and the finite-depth denominator factors
%
%       delta_minus = Omega_s - omega_h(K_s),
%       delta_plus  = Omega_s + omega_h(K_s),
%       beta_s = cosh(|K_s|*h)*delta_minus*delta_plus.
%
%   H is not inferred from beta_s and is not a canonical zero-section
%   choice. H=[] selects the original phase-locked MF12 particular. K=0 is
%   deliberately rejected because it is a mean/set-down or potential-gauge
%   mode rather than a finite-frequency gravity-wave oscillator.

validate_inputs(coeffs, Lx, Nx);

[K, etaParticular, phiParticular, omegaForced, betaMf12, ...
    multiplicity, label] = extract_particular(coeffs);

targetScale = max(1, max(abs(coeffs.kx(:))));
zeroTolerance = 64 .* eps(targetScale);
assert(all(abs(K) > zeroTolerance), ...
    'mf12_initial_family:zeroTargetUnsupported', ...
    ['K=0 third-order targets are mean/set-down or potential-gauge modes ', ...
    'and are not supported by this free-wave family.']);

count = numel(K);
if nargin < 4 || isempty(H)
    H = complex(zeros(count, 1));
else
    H = H(:);
    assert(numel(H) == count && all(isfinite(H)), ...
        'mf12_initial_family:coordinateShape', ...
        'H must contain one finite complex coefficient per target branch.');
end

targetKappa = abs(K);
omegaFree = sqrt(coeffs.g .* targetKappa .* ...
    tanh(coeffs.h .* targetKappa));
muFree = -omegaFree ./ targetKappa .* coth(coeffs.h .* targetKappa);
deltaMinus = omegaForced - omegaFree;
deltaPlus = omegaForced + omegaFree;
betaFactored = cosh(coeffs.h .* targetKappa) .* ...
    deltaMinus .* deltaPlus;

etaHomogeneous = H;
phiHomogeneous = 1i .* muFree .* H;
etaCoefficient = etaParticular + etaHomogeneous;
phiCoefficient = phiParticular + phiHomogeneous;

specEta = deposit_1d(K, etaCoefficient, Lx, Nx);
specPhi = deposit_1d(K, phiCoefficient, Lx, Nx);
eta = real(ifft(specEta)) .* Nx;
phiS = real(ifft(specPhi)) .* Nx;
x = (0:Nx - 1) .* (Lx ./ Nx);

specEtaParticular = deposit_1d(K, etaParticular, Lx, Nx);
specPhiParticular = deposit_1d(K, phiParticular, Lx, Nx);
etaParticularField = real(ifft(specEtaParticular)) .* Nx;
phiParticularField = real(ifft(specPhiParticular)) .* Nx;
etaHomogeneousField = eta - etaParticularField;
phiHomogeneousField = phiS - phiParticularField;

family.K = K;
family.target_sign = sign(K);
family.forced_frequency_sign = sign(omegaForced);
family.target_kappa = targetKappa;
family.omega_forced_intrinsic = omegaForced;
family.omega_free_intrinsic = omegaFree;
family.delta_minus = deltaMinus;
family.delta_plus = deltaPlus;
family.nearest_delta = select_nearest(deltaMinus, deltaPlus);
family.beta = betaMf12;
family.beta_factored = betaFactored;
family.beta_factorization_residual = betaMf12 - betaFactored;
family.eta_particular = etaParticular;
family.phi_particular = phiParticular;
family.psi_particular = phiParticular;
family.eta_particular_field = etaParticularField;
family.phi_particular_field = phiParticularField;
family.psi_particular_field = phiParticularField;
family.H = H;
family.eta_homogeneous = etaHomogeneous;
family.phi_homogeneous = phiHomogeneous;
family.psi_homogeneous = phiHomogeneous;
family.eta_homogeneous_field = etaHomogeneousField;
family.phi_homogeneous_field = phiHomogeneousField;
family.psi_homogeneous_field = phiHomogeneousField;
family.eta_total = etaCoefficient;
family.phi_total = phiCoefficient;
family.psi_total = phiCoefficient;
family.mu_free = muFree;
family.multiplicity = multiplicity;
family.label = label;
family.depth = coeffs.h;
family.target_coordinate_policy = "arbitrary_H_not_selected";
end

function validate_inputs(coeffs, Lx, Nx)
required = {'g', 'h', 'N', 'kx', 'ky', 'omega1', ...
    'kx_np2m', 'G_np2m', 'mu_np2m', 'A_np2m', 'B_np2m', ...
    'beta_np2m', 'kx_2npm', 'G_2npm', 'mu_2npm', 'A_2npm', ...
    'B_2npm', 'beta_2npm'};
for q = 1:numel(required)
    assert(isfield(coeffs, required{q}), ...
        'mf12_initial_family:missingCoefficient', ...
        'coeffs is missing required field %s.', required{q});
end
assert(isscalar(coeffs.g) && isfinite(coeffs.g) && coeffs.g > 0, ...
    'mf12_initial_family:invalidGravity', ...
    'coeffs.g must be a finite positive scalar.');
assert(isscalar(coeffs.h) && isfinite(coeffs.h) && coeffs.h > 0, ...
    'mf12_initial_family:finiteDepthRequired', ...
    'coeffs.h must be a finite positive depth.');
assert(coeffs.N >= 2 && numel(coeffs.kx) == coeffs.N && ...
    numel(coeffs.ky) == coeffs.N && numel(coeffs.omega1) == coeffs.N, ...
    'mf12_initial_family:invalidPrimaryArrays', ...
    'At least two primary modes with consistent coefficient arrays are required.');
if isfield(coeffs, 'superharmonic_only')
    assert(~coeffs.superharmonic_only, ...
        'mf12_initial_family:completeSignedCoefficientsRequired', ...
        ['The target family requires complete signed coefficients; use ', ...
        'mf12_direct_coefficients or enable_subharmonic=true.']);
end
expectedRepeatedCount = coeffs.N .* (coeffs.N - 1);
repeatedFields = {'kx_np2m', 'G_np2m', 'mu_np2m', 'A_np2m', ...
    'B_np2m', 'beta_np2m', 'kx_2npm', 'G_2npm', 'mu_2npm', ...
    'A_2npm', 'B_2npm', 'beta_2npm'};
for q = 1:numel(repeatedFields)
    assert(numel(coeffs.(repeatedFields{q})) == expectedRepeatedCount, ...
        'mf12_initial_family:incompleteSignedCoefficients', ...
        'Field %s does not contain every signed repeated branch.', ...
        repeatedFields{q});
end
assert(all(isfinite(coeffs.kx(:))) && all(abs(coeffs.ky(:)) < 1e-12), ...
    'mf12_initial_family:unidirectionalOnly', ...
    'Only finite one-dimensional primary wavenumbers with ky=0 are supported.');
assert(isscalar(Lx) && isfinite(Lx) && Lx > 0, ...
    'mf12_initial_family:invalidDomain', ...
    'Lx must be a finite positive scalar.');
assert(isscalar(Nx) && isfinite(Nx) && Nx >= 1 && Nx == round(Nx), ...
    'mf12_initial_family:invalidGrid', ...
    'Nx must be a positive integer.');
end

function [K, etaParticular, phiParticular, omegaForced, betaMf12, ...
    multiplicity, label] = extract_particular(coeffs)
K = zeros(0, 1);
etaParticular = complex(zeros(0, 1));
phiParticular = complex(zeros(0, 1));
omegaForced = zeros(0, 1);
betaMf12 = zeros(0, 1);
multiplicity = zeros(0, 1);
label = strings(0, 1);

pairIndex = 0;
for n = 1:coeffs.N
    for m = (n + 1):coeffs.N
        pairIndex = pairIndex + 1;
        idx = 2 .* pairIndex; % pm=-1
        [K, etaParticular, phiParticular, omegaForced, betaMf12, ...
            multiplicity, label] = add_branch(K, etaParticular, ...
            phiParticular, omegaForced, betaMf12, multiplicity, label, ...
            coeffs.kx_np2m(idx), ...
            coeffs.G_np2m(idx), coeffs.mu_np2m(idx), ...
            coeffs.A_np2m(idx), coeffs.B_np2m(idx), ...
            coeffs.omega1(n) - 2 .* coeffs.omega1(m), ...
            coeffs.beta_np2m(idx), 1, "n-2m");
        [K, etaParticular, phiParticular, omegaForced, betaMf12, ...
            multiplicity, label] = add_branch(K, etaParticular, ...
            phiParticular, omegaForced, betaMf12, multiplicity, label, ...
            coeffs.kx_2npm(idx), ...
            coeffs.G_2npm(idx), coeffs.mu_2npm(idx), ...
            coeffs.A_2npm(idx), coeffs.B_2npm(idx), ...
            2 .* coeffs.omega1(n) - coeffs.omega1(m), ...
            coeffs.beta_2npm(idx), 1, "2n-m");
    end
end

if coeffs.N < 3
    return;
end
tripleRequired = {'kx_npmpp', 'G_npmpp', 'mu_npmpp', 'A_npmpp', ...
    'B_npmpp', 'beta_npmpp'};
for q = 1:numel(tripleRequired)
    assert(isfield(coeffs, tripleRequired{q}), ...
        'mf12_initial_family:missingTripleCoefficient', ...
        'coeffs is missing required field %s.', tripleRequired{q});
end
expectedTripleCount = 4 .* nchoosek(coeffs.N, 3);
for q = 1:numel(tripleRequired)
    assert(numel(coeffs.(tripleRequired{q})) == expectedTripleCount, ...
        'mf12_initial_family:incompleteTripleCoefficients', ...
        'Field %s does not contain every signed all-distinct branch.', ...
        tripleRequired{q});
end

tripleIndex = 0;
for n = 1:coeffs.N
    for m = (n + 1):coeffs.N
        for signM = [1, -1]
            for p = (m + 1):coeffs.N
                for signP = [1, -1]
                    tripleIndex = tripleIndex + 1;
                    if signM == 1 && signP == 1
                        continue;
                    end
                    branchLabel = sprintf('n%+dm%+dp', signM, signP);
                    [K, etaParticular, phiParticular, omegaForced, ...
                        betaMf12, multiplicity, label] = add_branch( ...
                        K, etaParticular, phiParticular, omegaForced, ...
                        betaMf12, multiplicity, label, ...
                        coeffs.kx_npmpp(tripleIndex), ...
                        coeffs.G_npmpp(tripleIndex), ...
                        coeffs.mu_npmpp(tripleIndex), ...
                        coeffs.A_npmpp(tripleIndex), ...
                        coeffs.B_npmpp(tripleIndex), ...
                        coeffs.omega1(n) + signM .* coeffs.omega1(m) ...
                            + signP .* coeffs.omega1(p), ...
                        coeffs.beta_npmpp(tripleIndex), 2, ...
                        string(branchLabel));
                end
            end
        end
    end
end
end

function [K, etaCoefficient, phiCoefficient, omegaForced, betaMf12, ...
    multiplicity, label] = add_branch(K, etaCoefficient, phiCoefficient, ...
    omegaForced, betaMf12, multiplicity, label, k, G, mu, A, B, ...
    branchOmega, branchBeta, branchMultiplicity, name)
z = branchMultiplicity .* (A + 1i .* B);
K(end + 1, 1) = k;
etaCoefficient(end + 1, 1) = G .* z;
phiCoefficient(end + 1, 1) = 1i .* mu .* z;
omegaForced(end + 1, 1) = branchOmega;
betaMf12(end + 1, 1) = branchBeta;
multiplicity(end + 1, 1) = branchMultiplicity;
label(end + 1, 1) = name;
end

function nearest = select_nearest(deltaMinus, deltaPlus)
nearest = deltaMinus;
usePlus = abs(deltaPlus) < abs(deltaMinus);
nearest(usePlus) = deltaPlus(usePlus);
end

function spectrum = deposit_1d(K, values, Lx, Nx)
dk = 2 .* pi ./ Lx;
u = K ./ dk;
base = floor(u);
fraction = u - base;
tol = 1e-12;
fraction(abs(fraction) < tol) = 0;
fraction(abs(fraction - 1) < tol) = 1;
indices = [mod(base, Nx) + 1; mod(base + 1, Nx) + 1];
weights = [1 - fraction; fraction];
spectrum = accumarray(indices, [values .* weights(1:numel(values)); ...
    values .* weights(numel(values) + 1:end)], [Nx, 1], @sum, 0);
end
