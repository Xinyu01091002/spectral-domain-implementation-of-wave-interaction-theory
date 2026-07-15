function catalogue = ...
    janssen_deepwater_canonical_t0_ordered_triple_coefficients_1d(coeffs)
%JANSSEN_DEEPWATER_CANONICAL_T0_ORDERED_TRIPLE_COEFFICIENTS_1D Phase-one map.
%   Builds the complete one-conjugate cubic canonical sector at t=0 from
%   the ordered sum over (i,j,l), with target
%
%       K = k_i + k_j - k_l.
%
%   Every ordered triple is visited exactly once.  Equal-index action
%   channels use their continuous diagonal limit; all other nonzero
%   targets use the regular Janssen B2+B3 map.  Contributions that collide
%   at the same K are summed before being returned.  K=0 is omitted because
%   it is a mass/potential-gauge mode rather than a gravity-wave oscillator.
%
%   This coefficient layer uses only the canonical primary coordinates
%   c=a+i*b. It does not include the all-positive c_i*c_j*c_l cubic
%   superharmonic sector, add target_free data, or evaluate the
%   phase-locked quotient -T/detuning.

required = {'a', 'b', 'kx', 'ky', 'g'};
for q = 1:numel(required)
    assert(isfield(coeffs, required{q}), ...
        'janssen_ordered_t0:missingField', ...
        'coeffs is missing field %s.', required{q});
end

c = coeffs.a(:).'+ 1i .* coeffs.b(:).';
k = coeffs.kx(:).';
ky = coeffs.ky(:).';
g = coeffs.g;
N = numel(c);
assert(numel(k) == N && numel(ky) == N, ...
    'janssen_ordered_t0:shapeMismatch', ...
    'a, b, kx, and ky must have equal lengths.');
assert(isscalar(g) && isfinite(g) && g > 0, ...
    'janssen_ordered_t0:gravity', 'g must be a finite positive scalar.');
assert(all(isfinite(k) & k > 0) && all(abs(ky) < 1e-12), ...
    'janssen_ordered_t0:scope', ...
    'Only finite positive, unidirectional kx values are supported.');

omega = sqrt(g .* k);
maximumCount = N.^3;
rawI = zeros(maximumCount, 1);
rawJ = zeros(maximumCount, 1);
rawL = zeros(maximumCount, 1);
rawK = zeros(maximumCount, 1);
rawOmega = zeros(maximumCount, 1);
rawEta = complex(zeros(maximumCount, 1));
rawPhiS = complex(zeros(maximumCount, 1));
rawKind = strings(maximumCount, 1);
omittedI = zeros(maximumCount, 1);
omittedJ = zeros(maximumCount, 1);
omittedL = zeros(maximumCount, 1);
omittedKind = strings(maximumCount, 1);
retainedCount = 0;
omittedCount = 0;

for i = 1:N
    for j = 1:N
        for l = 1:N
            kind = classify_ordered_triple(i, j, l);
            target = k(i) + k(j) - k(l);
            if abs(target) < 1e-12
                omittedCount = omittedCount + 1;
                omittedI(omittedCount) = i;
                omittedJ(omittedCount) = j;
                omittedL(omittedCount) = l;
                omittedKind(omittedCount) = kind;
                continue;
            end

            amplitude = c(i) .* c(j) .* conj(c(l));
            if startsWith(kind, "diagonal")
                if l == j
                    carrierIndex = i;
                else
                    carrierIndex = j;
                end
                carrierK = k(carrierIndex);
                carrierOmega = omega(carrierIndex);
                cancelledOmega = omega(l);
                etaKernel = -carrierK.^2 ./ 8;
                phiSKernel = -carrierK .* ...
                    (carrierOmega + 2 .* cancelledOmega) ./ 8;
            else
                % One ordered non-diagonal contribution carries the common
                % denominator 4*f_i*f_j*f_l.  Thus i=j reproduces one
                % repeated term, while the two (i,j,l)/(j,i,l)
                % permutations sum to the existing all-distinct factor 2.
                b2 = janssen_deepwater_b2_1d( ...
                    target, k(l), k(i), k(j), g);
                b3 = janssen_deepwater_b3_1d( ...
                    -target, k(i), k(j), k(l), g);
                omegaTarget = sqrt(g .* abs(target));
                fTarget = sqrt(omegaTarget ./ (2 .* g));
                hTarget = sqrt(g ./ (2 .* omegaTarget));
                fProduct = prod(sqrt(omega([i, j, l]) ./ (2 .* g)));
                etaKernel = fTarget .* (b2.value + b3.value) ./ ...
                    (4 .* fProduct);
                phiSKernel = hTarget .* (b2.value - b3.value) ./ ...
                    (4 .* fProduct);
            end

            retainedCount = retainedCount + 1;
            rawI(retainedCount) = i;
            rawJ(retainedCount) = j;
            rawL(retainedCount) = l;
            rawK(retainedCount) = target;
            rawOmega(retainedCount) = omega(i) + omega(j) - omega(l);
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
omittedI = omittedI(1:omittedCount);
omittedJ = omittedJ(1:omittedCount);
omittedL = omittedL(1:omittedCount);
omittedKind = omittedKind(1:omittedCount);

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
catalogue.omittedZero.i = omittedI;
catalogue.omittedZero.j = omittedJ;
catalogue.omittedZero.l = omittedL;
catalogue.omittedZero.kind = omittedKind;
catalogue.orderedTripleCount = maximumCount;
catalogue.retainedOrderedTripleCount = retainedCount;
catalogue.omittedZeroCount = omittedCount;
catalogue.ordering = "ordered_i_j_l";
catalogue.time = "t0_only";
catalogue.gauge = "janssen_continuous_deepwater_1d";
catalogue.zeroWavenumberPolicy = "excluded_mass_and_potential_gauge_mode";
end

function kind = classify_ordered_triple(i, j, l)
if i == j && j == l
    kind = "diagonal_self";
elseif l == i || l == j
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
scale = max(1, max(abs(sortedK)));
tolerance = 64 .* eps(scale);
groupStart = [true; abs(diff(sortedK)) > tolerance];
sortedGroup = cumsum(groupStart);
groupCount = sortedGroup(end);
targetK = accumarray(sortedGroup, sortedK, [groupCount, 1], @mean);
eta = accumarray(sortedGroup, sortedEta, [groupCount, 1], @sum);
phiS = accumarray(sortedGroup, sortedPhiS, [groupCount, 1], @sum);
multiplicity = accumarray(sortedGroup, 1, [groupCount, 1], @sum);
rawGroup = zeros(size(rawK));
rawGroup(order) = sortedGroup;
end
