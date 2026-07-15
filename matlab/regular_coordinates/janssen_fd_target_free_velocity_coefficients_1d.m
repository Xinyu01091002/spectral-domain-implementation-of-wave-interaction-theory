function catalogue = ...
    janssen_fd_target_free_velocity_coefficients_1d(coeffs, kp)
%JANSSEN_FD_TARGET_FREE_VELOCITY_COEFFICIENTS_1D Initial target velocities.
%   For distinct positive unidirectional primary atoms c_i, accumulate the
%   finite-depth Zakharov forcing of every nonzero, nonprimary ordered
%   target K=k_i+k_j-k_l.  The instantaneous target coordinate remains
%   zero, b_K(0)=0, while its physical elevation-coordinate velocity is
%
%     dot(c_K)(0) = -i f_K T(K,k_l,k_i,k_j)
%                    c_i c_j conj(c_l)/(4 f_i f_j f_l).
%
%   No four-wave detuning is divided by.  Action-diagonal tuples are
%   recorded for the separate nonlinear-frequency primitive.

required = {'a', 'b', 'kx', 'ky', 'g', 'h'};
for fieldIndex = 1:numel(required)
    assert(isfield(coeffs, required{fieldIndex}), ...
        'janssen_fd_target_velocity:missingField', ...
        'coeffs is missing field %s.', required{fieldIndex});
end

c = coeffs.a(:).' + 1i .* coeffs.b(:).';
k = coeffs.kx(:).';
ky = coeffs.ky(:).';
g = coeffs.g;
h = coeffs.h;
N = numel(c);
assert(N >= 1 && numel(k) == N && numel(ky) == N && ...
    all(isfinite(c)), ...
    'janssen_fd_target_velocity:shape', ...
    'a, b, kx, and ky must have equal nonzero finite lengths.');
assert(isscalar(g) && isfinite(g) && g > 0 && ...
    isscalar(h) && isreal(h) && h > 0 && ~isnan(h) && ...
    isscalar(kp) && isfinite(kp) && kp > 0 && kp * h >= 0.6, ...
    'janssen_fd_target_velocity:parameters', ...
    'The target-velocity gate requires g>0, h>0, and k_p h>=0.6.');
assert(all(isfinite(k) & k > 0) && numel(unique(k)) == N && ...
    all(abs(ky) < 1e-12), ...
    'janssen_fd_target_velocity:scope', ...
    'Only distinct positive unidirectional primary atoms are supported.');

omega = janssen_finite_depth_omega_1d(k, g, h);
f = sqrt(omega ./ (2 .* g));
maximumCount = N.^3;
rawI = zeros(maximumCount, 1);
rawJ = zeros(maximumCount, 1);
rawL = zeros(maximumCount, 1);
rawK = zeros(maximumCount, 1);
rawT = zeros(maximumCount, 1);
rawDetuning = zeros(maximumCount, 1);
rawDotC = complex(zeros(maximumCount, 1));
rawDotPsi = complex(zeros(maximumCount, 1));
skippedKind = strings(maximumCount, 1);
skippedI = zeros(maximumCount, 1);
skippedJ = zeros(maximumCount, 1);
skippedL = zeros(maximumCount, 1);
skippedK = zeros(maximumCount, 1);
retainedCount = 0;
skippedCount = 0;
tolerance = 64 .* eps(max(1, max(k)));

for i = 1:N
    for j = 1:N
        for ell = 1:N
            target = k(i) + k(j) - k(ell);
            if ell == i || ell == j
                [skippedCount, skippedI, skippedJ, skippedL, ...
                    skippedK, skippedKind] = record_skip( ...
                    skippedCount, skippedI, skippedJ, skippedL, ...
                    skippedK, skippedKind, i, j, ell, target, ...
                    "action_diagonal");
                continue;
            end
            if all(abs(target) <= tolerance)
                [skippedCount, skippedI, skippedJ, skippedL, ...
                    skippedK, skippedKind] = record_skip( ...
                    skippedCount, skippedI, skippedJ, skippedL, ...
                    skippedK, skippedKind, i, j, ell, target, "zero_mode");
                continue;
            end
            if any(abs(target - k) <= tolerance)
                [skippedCount, skippedI, skippedJ, skippedL, ...
                    skippedK, skippedKind] = record_skip( ...
                    skippedCount, skippedI, skippedJ, skippedL, ...
                    skippedK, skippedKind, i, j, ell, target, ...
                    "primary_collision");
                continue;
            end

            kernel = janssen_finite_depth_t_1d( ...
                target, k(ell), k(i), k(j), g, h);
            omegaTarget = janssen_finite_depth_omega_1d( ...
                target, g, h);
            fTarget = sqrt(omegaTarget ./ (2 .* g));
            muTarget = -g ./ omegaTarget;
            amplitude = c(i) .* c(j) .* conj(c(ell));
            mapping = fTarget ./ (4 .* f(i) .* f(j) .* f(ell));
            dotC = -1i .* mapping .* kernel.value .* amplitude;

            retainedCount = retainedCount + 1;
            rawI(retainedCount) = i;
            rawJ(retainedCount) = j;
            rawL(retainedCount) = ell;
            rawK(retainedCount) = target;
            rawT(retainedCount) = kernel.value;
            rawDetuning(retainedCount) = kernel.detuning;
            rawDotC(retainedCount) = dotC;
            rawDotPsi(retainedCount) = 1i .* muTarget .* dotC;
        end
    end
end

rawI = rawI(1:retainedCount);
rawJ = rawJ(1:retainedCount);
rawL = rawL(1:retainedCount);
rawK = rawK(1:retainedCount);
rawT = rawT(1:retainedCount);
rawDetuning = rawDetuning(1:retainedCount);
rawDotC = rawDotC(1:retainedCount);
rawDotPsi = rawDotPsi(1:retainedCount);
skippedI = skippedI(1:skippedCount);
skippedJ = skippedJ(1:skippedCount);
skippedL = skippedL(1:skippedCount);
skippedK = skippedK(1:skippedCount);
skippedKind = skippedKind(1:skippedCount);

[targetK, dotC, dotPsi, multiplicity, rawGroup] = ...
    aggregate_targets(rawK, rawDotC, rawDotPsi);
catalogue.kx = targetK;
catalogue.dotC = dotC;
catalogue.dotEtaCoefficient = dotC;
catalogue.dotPhiSCoefficient = dotPsi;
catalogue.multiplicity = multiplicity;
catalogue.raw.i = rawI;
catalogue.raw.j = rawJ;
catalogue.raw.l = rawL;
catalogue.raw.kx = rawK;
catalogue.raw.T = rawT;
catalogue.raw.detuning = rawDetuning;
catalogue.raw.dotC = rawDotC;
catalogue.raw.dotPhiS = rawDotPsi;
catalogue.raw.group = rawGroup;
catalogue.skipped.i = skippedI;
catalogue.skipped.j = skippedJ;
catalogue.skipped.l = skippedL;
catalogue.skipped.kx = skippedK;
catalogue.skipped.kind = skippedKind;
catalogue.retainedOrderedTripleCount = retainedCount;
catalogue.skippedCount = skippedCount;
catalogue.instantaneousCoordinate = "b_K(0)=0";
catalogue.evolution = "dot_b_K_from_finite_depth_Zakharov_T";
catalogue.detuningDivisionUsed = false;
catalogue.kp = kp;
catalogue.depth = h;
end

function [count, iValues, jValues, lValues, kValues, kinds] = ...
    record_skip(count, iValues, jValues, lValues, kValues, kinds, ...
    i, j, ell, target, kind)
count = count + 1;
iValues(count) = i;
jValues(count) = j;
lValues(count) = ell;
kValues(count) = target;
kinds(count) = kind;
end

function [targetK, dotC, dotPsi, multiplicity, rawGroup] = ...
    aggregate_targets(rawK, rawDotC, rawDotPsi)
if isempty(rawK)
    targetK = zeros(0, 1);
    dotC = complex(zeros(0, 1));
    dotPsi = complex(zeros(0, 1));
    multiplicity = zeros(0, 1);
    rawGroup = zeros(0, 1);
    return;
end
[sortedK, order] = sort(rawK);
scale = max(1, max(abs(sortedK)));
sortedGroup = cumsum([true; abs(diff(sortedK)) > 64 .* eps(scale)]);
groupCount = sortedGroup(end);
targetK = accumarray(sortedGroup, sortedK, [groupCount, 1], @mean);
dotC = accumarray(sortedGroup, rawDotC(order), ...
    [groupCount, 1], @sum);
dotPsi = accumarray(sortedGroup, rawDotPsi(order), ...
    [groupCount, 1], @sum);
multiplicity = accumarray(sortedGroup, 1, [groupCount, 1], @sum);
rawGroup = zeros(size(rawK));
rawGroup(order) = sortedGroup;
end
