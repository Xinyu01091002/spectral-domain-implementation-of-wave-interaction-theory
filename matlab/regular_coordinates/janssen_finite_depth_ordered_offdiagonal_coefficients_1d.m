function catalogue = ...
    janssen_finite_depth_ordered_offdiagonal_coefficients_1d(coeffs, kp)
%JANSSEN_FINITE_DEPTH_ORDERED_OFFDIAGONAL_COEFFICIENTS_1D Cubic map.
%   Build only the off-diagonal one-conjugate cubic Janssen sector at t=0
%   from every ordered triple (i,j,l), with target
%
%       K = k_i + k_j - k_l.
%
%   Action-diagonal triples l=i or l=j are recorded and skipped: this
%   function does not implement or infer their finite-depth limits.  K=0
%   off-diagonal triples are recorded separately and are not evaluated as
%   gravity-wave oscillators.  Every retained ordered contribution uses
%   the common denominator 4*f_i*f_j*f_l.  Thus the two i/j permutations
%   of an all-distinct interaction recover the conventional factor 1/2,
%   while i=j gives one repeated contribution with factor 1/4.
%
%   Scope is positive, distinct, unidirectional primary wavenumbers and
%   k_p*d>=0.6.  h=Inf is accepted as the exact deep-water boundary.

required = {'a', 'b', 'kx', 'ky', 'g', 'h'};
for fieldIndex = 1:numel(required)
    assert(isfield(coeffs, required{fieldIndex}), ...
        'janssen_fd_ordered_offdiagonal:missingField', ...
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
    'janssen_fd_ordered_offdiagonal:shapeMismatch', ...
    'a, b, kx, and ky must have equal nonzero lengths.');
assert(all(isfinite(c)), ...
    'janssen_fd_ordered_offdiagonal:amplitude', ...
    'Primary canonical amplitudes must be finite.');
assert(isscalar(g) && isfinite(g) && g > 0, ...
    'janssen_fd_ordered_offdiagonal:gravity', ...
    'g must be a finite positive scalar.');
validDepth = isscalar(h) && isreal(h) && h > 0 && ~isnan(h);
validPeak = isscalar(kp) && isfinite(kp) && isreal(kp) && kp > 0;
assert(validDepth && validPeak && kp * h >= 0.6, ...
    'janssen_fd_ordered_offdiagonal:depthScope', ...
    'The ordered gate requires h>0 and k_p*d >= 0.6.');
positiveDistinct = all(isfinite(k) & k > 0) && ...
    numel(unique(k)) == N;
assert(positiveDistinct && all(abs(ky) < 1e-12), ...
    'janssen_fd_ordered_offdiagonal:scope', ...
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
diagonalI = zeros(maximumCount, 1);
diagonalJ = zeros(maximumCount, 1);
diagonalL = zeros(maximumCount, 1);
diagonalK = zeros(maximumCount, 1);
diagonalKind = strings(maximumCount, 1);
retainedCount = 0;
zeroCount = 0;
diagonalCount = 0;
targetTolerance = 64 .* eps(max(1, max(k)));

for i = 1:N
    for j = 1:N
        for ell = 1:N
            target = k(i) + k(j) - k(ell);
            if ell == i || ell == j
                diagonalCount = diagonalCount + 1;
                diagonalI(diagonalCount) = i;
                diagonalJ(diagonalCount) = j;
                diagonalL(diagonalCount) = ell;
                diagonalK(diagonalCount) = target;
                if i == j && j == ell
                    diagonalKind(diagonalCount) = "diagonal_self";
                else
                    diagonalKind(diagonalCount) = "diagonal_cross";
                end
                continue;
            end

            if i == j
                kind = "repeated";
            else
                kind = "distinct_ordered";
            end
            if all(abs(target) <= targetTolerance)
                zeroCount = zeroCount + 1;
                zeroI(zeroCount) = i;
                zeroJ(zeroCount) = j;
                zeroL(zeroCount) = ell;
                zeroKind(zeroCount) = kind;
                continue;
            end

            b2 = janssen_finite_depth_b2_1d( ...
                target, k(ell), k(i), k(j), g, h);
            b3 = janssen_finite_depth_b3_1d( ...
                -target, k(i), k(j), k(ell), g, h);
            omegaTarget = janssen_finite_depth_omega_1d(target, g, h);
            fTarget = sqrt(omegaTarget ./ (2 .* g));
            linearHTarget = sqrt(g ./ (2 .* omegaTarget));
            fProduct = prod(sqrt(omega([i, j, ell]) ./ (2 .* g)));
            etaKernel = fTarget .* (b2.value + b3.value) ./ ...
                (4 .* fProduct);
            phiSKernel = linearHTarget .* (b2.value - b3.value) ./ ...
                (4 .* fProduct);
            amplitude = c(i) .* c(j) .* conj(c(ell));

            retainedCount = retainedCount + 1;
            rawI(retainedCount) = i;
            rawJ(retainedCount) = j;
            rawL(retainedCount) = ell;
            rawK(retainedCount) = target;
            rawOmega(retainedCount) = omega(i) + omega(j) - omega(ell);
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
diagonalI = diagonalI(1:diagonalCount);
diagonalJ = diagonalJ(1:diagonalCount);
diagonalL = diagonalL(1:diagonalCount);
diagonalK = diagonalK(1:diagonalCount);
diagonalKind = diagonalKind(1:diagonalCount);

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
catalogue.skippedDiagonal.i = diagonalI;
catalogue.skippedDiagonal.j = diagonalJ;
catalogue.skippedDiagonal.l = diagonalL;
catalogue.skippedDiagonal.kx = diagonalK;
catalogue.skippedDiagonal.kind = diagonalKind;
catalogue.orderedTripleCount = maximumCount;
catalogue.offdiagonalOrderedTripleCount = N .* (N - 1).^2;
catalogue.retainedOrderedTripleCount = retainedCount;
catalogue.omittedZeroCount = zeroCount;
catalogue.skippedDiagonalCount = diagonalCount;
catalogue.ordering = "ordered_i_j_l";
catalogue.sector = "offdiagonal_only";
catalogue.time = "t0_only";
catalogue.gauge = "janssen_lambda_zero_continuous_finite_depth_1d";
catalogue.normalization = "one_ordered_term_denominator_4";
catalogue.diagonalPolicy = "recorded_not_implemented";
catalogue.zeroWavenumberPolicy = ...
    "recorded_excluded_mass_and_potential_gauge_mode";
catalogue.kp = kp;
catalogue.depth = h;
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
