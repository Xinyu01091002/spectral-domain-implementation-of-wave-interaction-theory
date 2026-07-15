function catalogue = ...
    janssen_fd_discrete_atom_ordered_coefficients_1d(coeffs, kp)
%JANSSEN_FD_DISCRETE_ATOM_ORDERED_COEFFICIENTS_1D Cubic catalogue.
%   Build the complete finite-depth one-conjugate cubic sector at t=0
%   from every ordered triple (i,j,l), with target
%
%       K = k_i + k_j - k_l.
%
%   The input modes are discrete canonical atoms.  The unique self tuple
%   (i,i,i) uses the analytic finite-depth single-wave action atom.  Each
%   diagonal cross tuple uses one placement of the finite-depth cross
%   action kernel.  No factor two is added: ordered enumeration supplies
%   the two placements naturally.  Non-diagonal nonzero targets use the
%   established finite-depth B2+B3 formula, while K=0 targets are recorded
%   and excluded as mass/potential-gauge modes.
%
%   This catalogue does not assign pointwise diagonal values to a
%   continuous spectral density.  That problem requires a separate
%   principal-value prescription.  Scope is distinct positive
%   unidirectional primary modes and the global gate k_p*h>=0.6; individual
%   components may have k*h<0.6.  h=Inf is the exact deep-water boundary.

required = {'a', 'b', 'kx', 'ky', 'g', 'h'};
for fieldIndex = 1:numel(required)
    assert(isfield(coeffs, required{fieldIndex}), ...
        'janssen_fd_discrete_atom_ordered:missingField', ...
        'coeffs is missing field %s.', required{fieldIndex});
end

c = coeffs.a(:).' + 1i .* coeffs.b(:).';
k = coeffs.kx(:).';
ky = coeffs.ky(:).';
g = coeffs.g;
h = coeffs.h;
N = numel(c);
shapeIsValid = N >= 1 && numel(k) == N && numel(ky) == N;
assert(shapeIsValid, ...
    'janssen_fd_discrete_atom_ordered:shapeMismatch', ...
    'a, b, kx, and ky must have equal nonzero lengths.');
assert(all(isfinite(c)), ...
    'janssen_fd_discrete_atom_ordered:amplitude', ...
    'Primary canonical amplitudes must be finite.');
assert(isscalar(g) && isreal(g) && isfinite(g) && g > 0, ...
    'janssen_fd_discrete_atom_ordered:gravity', ...
    'g must be a finite positive scalar.');
validDepth = isscalar(h) && isreal(h) && h > 0 && ~isnan(h);
validPeak = isscalar(kp) && isreal(kp) && isfinite(kp) && kp > 0;
assert(validDepth && validPeak && kp * h >= 0.6, ...
    'janssen_fd_discrete_atom_ordered:depthScope', ...
    'The global catalogue gate requires h>0 and k_p*h >= 0.6.');
positiveDistinct = all(isfinite(k) & k > 0) && ...
    numel(unique(k)) == N;
assert(positiveDistinct && all(abs(ky) < 1e-12), ...
    'janssen_fd_discrete_atom_ordered:scope', ...
    'Only distinct positive unidirectional primary modes are supported.');

omega = janssen_finite_depth_omega_1d(k, g, h);
maximumCount = N.^3;
rawI = zeros(maximumCount, 1);
rawJ = zeros(maximumCount, 1);
rawL = zeros(maximumCount, 1);
rawK = zeros(maximumCount, 1);
rawOmega = zeros(maximumCount, 1);
rawEta = complex(zeros(maximumCount, 1));
rawPhiS = complex(zeros(maximumCount, 1));
rawKind = strings(maximumCount, 1);
zeroI = zeros(maximumCount, 1);
zeroJ = zeros(maximumCount, 1);
zeroL = zeros(maximumCount, 1);
zeroKind = strings(maximumCount, 1);
retainedCount = 0;
zeroCount = 0;
targetTolerance = 64 .* eps(max(1, max(k)));

for i = 1:N
    for j = 1:N
        for ell = 1:N
            kind = classify_ordered_triple(i, j, ell);
            target = k(i) + k(j) - k(ell);
            if ~startsWith(kind, "diagonal") && ...
                    all(abs(target) <= targetTolerance)
                zeroCount = zeroCount + 1;
                zeroI(zeroCount) = i;
                zeroJ(zeroCount) = j;
                zeroL(zeroCount) = ell;
                zeroKind(zeroCount) = kind;
                continue;
            end

            amplitude = c(i) .* c(j) .* conj(c(ell));
            if kind == "diagonal_self"
                action = janssen_finite_depth_single_wave_action_1d( ...
                    k(i), g, h);
                etaKernel = action.etaSelf;
                phiSKernel = action.phiSSelf;
            elseif kind == "diagonal_cross"
                if ell == j
                    targetIndex = i;
                    actionIndex = j;
                else
                    targetIndex = j;
                    actionIndex = i;
                end
                action = janssen_finite_depth_action_cross_1d( ...
                    k(targetIndex), k(actionIndex), g, h);
                etaKernel = action.gammaEta;
                phiSKernel = action.gammaPhiS;
            else
                b2 = janssen_finite_depth_b2_1d( ...
                    target, k(ell), k(i), k(j), g, h);
                b3 = janssen_finite_depth_b3_1d( ...
                    -target, k(i), k(j), k(ell), g, h);
                omegaTarget = janssen_finite_depth_omega_1d( ...
                    target, g, h);
                fTarget = sqrt(omegaTarget ./ (2 .* g));
                linearHTarget = sqrt(g ./ (2 .* omegaTarget));
                fProduct = prod(sqrt( ...
                    omega([i, j, ell]) ./ (2 .* g)));
                etaKernel = fTarget .* (b2.value + b3.value) ./ ...
                    (4 .* fProduct);
                phiSKernel = linearHTarget .* ...
                    (b2.value - b3.value) ./ (4 .* fProduct);
            end

            retainedCount = retainedCount + 1;
            rawI(retainedCount) = i;
            rawJ(retainedCount) = j;
            rawL(retainedCount) = ell;
            rawK(retainedCount) = target;
            rawOmega(retainedCount) = ...
                omega(i) + omega(j) - omega(ell);
            rawEta(retainedCount) = etaKernel .* amplitude;
            rawPhiS(retainedCount) = phiSKernel .* amplitude;
            rawKind(retainedCount) = kind;
        end
    end
end

rawI = rawI(1:retainedCount);
rawJ = rawJ(1:retainedCount);
rawL = rawL(1:retainedCount);
rawK = rawK(1:retainedCount);
rawOmega = rawOmega(1:retainedCount);
rawEta = rawEta(1:retainedCount);
rawPhiS = rawPhiS(1:retainedCount);
rawKind = rawKind(1:retainedCount);
zeroI = zeroI(1:zeroCount);
zeroJ = zeroJ(1:zeroCount);
zeroL = zeroL(1:zeroCount);
zeroKind = zeroKind(1:zeroCount);

[targetK, etaCoefficient, phiSCoefficient, multiplicity, rawGroup] = ...
    aggregate_equal_targets(rawK, rawEta, rawPhiS);

catalogue.kx = targetK;
catalogue.etaCoefficient = etaCoefficient;
catalogue.phiSCoefficient = phiSCoefficient;
catalogue.phiCoefficient = -1i .* phiSCoefficient;
catalogue.multiplicity = multiplicity;
catalogue.raw.i = rawI;
catalogue.raw.j = rawJ;
catalogue.raw.l = rawL;
catalogue.raw.kx = rawK;
catalogue.raw.omegaCombination = rawOmega;
catalogue.raw.etaCoefficient = rawEta;
catalogue.raw.phiSCoefficient = rawPhiS;
catalogue.raw.kind = rawKind;
catalogue.raw.group = rawGroup;
catalogue.omittedZero.i = zeroI;
catalogue.omittedZero.j = zeroJ;
catalogue.omittedZero.l = zeroL;
catalogue.omittedZero.kind = zeroKind;
catalogue.orderedTripleCount = maximumCount;
catalogue.diagonalSelfCount = N;
catalogue.diagonalCrossOrderedTripleCount = 2 .* N .* (N - 1);
catalogue.diagonalOrderedTripleCount = 2 .* N.^2 - N;
catalogue.offdiagonalOrderedTripleCount = N .* (N - 1).^2;
catalogue.retainedOrderedTripleCount = retainedCount;
catalogue.omittedZeroCount = zeroCount;
catalogue.ordering = "ordered_i_j_l";
catalogue.sector = "complete_one_conjugate_cubic";
catalogue.time = "t0_only";
catalogue.gauge = "janssen_lambda_zero_finite_depth_discrete_atoms";
catalogue.normalization = ...
    "one_ordered_term_no_extra_cross_multiplicity";
catalogue.diagonalPolicy = ...
    "analytic_self_and_one_cross_atom_per_ordered_placement";
catalogue.zeroWavenumberPolicy = ...
    "recorded_excluded_mass_and_potential_gauge_mode";
catalogue.inputSemantics = "discrete_atoms";
catalogue.continuousDensityPolicy = "not_supported_requires_pv";
catalogue.depthGatePolicy = "global_kp_times_h_at_least_0p6";
catalogue.kp = kp;
catalogue.depth = h;
end

function kind = classify_ordered_triple(i, j, ell)
if i == j && j == ell
    kind = "diagonal_self";
elseif ell == i || ell == j
    kind = "diagonal_cross";
elseif i == j
    kind = "repeated";
else
    kind = "distinct_ordered";
end
end

function [targetK, eta, phiS, multiplicity, rawGroup] = ...
    aggregate_equal_targets(rawK, rawEta, rawPhiS)
if isempty(rawK)
    targetK = zeros(0, 1);
    eta = complex(zeros(0, 1));
    phiS = complex(zeros(0, 1));
    multiplicity = zeros(0, 1);
    rawGroup = zeros(0, 1);
    return;
end

[sortedK, order] = sort(rawK);
sortedEta = rawEta(order);
sortedPhiS = rawPhiS(order);
tolerance = 64 .* eps(max(1, max(abs(sortedK))));
sortedGroup = cumsum([true; abs(diff(sortedK)) > tolerance]);
groupCount = sortedGroup(end);
targetK = accumarray(sortedGroup, sortedK, [groupCount, 1], @mean);
eta = accumarray(sortedGroup, sortedEta, [groupCount, 1], @sum);
phiS = accumarray(sortedGroup, sortedPhiS, [groupCount, 1], @sum);
multiplicity = accumarray(sortedGroup, 1, [groupCount, 1], @sum);
rawGroup = zeros(size(rawK));
rawGroup(order) = sortedGroup;
end
