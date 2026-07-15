function diagnostics = finite_depth_unidirectional_detuning_diagnostics_1d( ...
    k, h, g, opts)
%FINITE_DEPTH_UNIDIRECTIONAL_DETUNING_DIAGNOSTICS_1D Small-divisor audit.
%   DIAGNOSTICS = FINITE_DEPTH_UNIDIRECTIONAL_DETUNING_DIAGNOSTICS_1D(
%   K,H,G,OPTS) evaluates the finite-depth gravity-wave detunings needed
%   before constructing a one-dimensional cubic canonical surface map.
%   K contains distinct positive primary wavenumbers. The routine does not
%   divide by a detuning and therefore remains safe on collision and zero-
%   target sets.
%
%   The triad tables contain
%
%     delta3Sum        = omega_i + omega_j - omega_(k_i+k_j),
%     delta3Difference = omega_i - omega_j - omega_(k_i-k_j), k_i>k_j.
%
%   The ordered quartet table uses K_ijl=k_i+k_j-k_l and
%   Omega_ijl=omega_i+omega_j-omega_l. It records both factors of the
%   forced boundary-value denominator,
%
%     delta4Minus = Omega_ijl - omega_|K_ijl|,
%     delta4Plus  = Omega_ijl + omega_|K_ijl|.
%
%   Exact label collisions (i=l or j=l), near-collision neighborhoods,
%   K=0, and targets with |K|h below a configurable threshold are tagged
%   separately. No resonance or regularity conclusion is inferred here.

arguments
    k (1,:) double {mustBeFinite, mustBePositive}
    h (1,1) double {mustBePositive}
    g (1,1) double {mustBeFinite, mustBePositive}
    opts (1,1) struct = struct()
end

k = k(:).';
opts = apply_option_defaults(opts, k);
kpDepth = opts.kp .* h;
if ~isinf(kpDepth)
    assert(kpDepth >= opts.minimumKpDepth, ...
        'finite_depth_detuning:peakDepthOutOfScope', ...
        'This diagnostic requires k_p*d >= %g.', opts.minimumKpDepth);
end
assert(numel(unique(k)) == numel(k), ...
    'finite_depth_detuning:duplicateWavenumbers', ...
    'Primary wavenumbers must be distinct.');

N = numel(k);
omega = gravity_omega(k, h, g);
omegaP = gravity_omega(opts.kp, h, g);
zeroKTolerance = opts.zeroKRelativeTolerance .* opts.kp;
nearCollisionWidth = opts.nearCollisionRelativeWidth .* opts.kp;

numSumTriads = N .* (N + 1) ./ 2;
sumI = zeros(numSumTriads, 1);
sumJ = zeros(numSumTriads, 1);
sumTargetK = zeros(numSumTriads, 1);
sumDelta = zeros(numSumTriads, 1);
sumRelative = zeros(numSumTriads, 1);
row = 0;
for i = 1:N
    for j = i:N
        row = row + 1;
        targetK = k(i) + k(j);
        targetOmega = gravity_omega(targetK, h, g);
        delta = omega(i) + omega(j) - targetOmega;
        scale = omega(i) + omega(j) + targetOmega;
        sumI(row) = i;
        sumJ(row) = j;
        sumTargetK(row) = targetK;
        sumDelta(row) = delta;
        sumRelative(row) = abs(delta) ./ scale;
    end
end

numDifferenceTriads = N .* (N - 1) ./ 2;
diffI = zeros(numDifferenceTriads, 1);
diffJ = zeros(numDifferenceTriads, 1);
diffTargetK = zeros(numDifferenceTriads, 1);
diffDelta = zeros(numDifferenceTriads, 1);
diffRelative = zeros(numDifferenceTriads, 1);
row = 0;
for i = 2:N
    for j = 1:(i - 1)
        row = row + 1;
        if k(i) > k(j)
            high = i;
            low = j;
        else
            high = j;
            low = i;
        end
        targetK = k(high) - k(low);
        targetOmega = gravity_omega(targetK, h, g);
        delta = omega(high) - omega(low) - targetOmega;
        scale = omega(high) + omega(low) + targetOmega;
        diffI(row) = high;
        diffJ(row) = low;
        diffTargetK(row) = targetK;
        diffDelta(row) = delta;
        diffRelative(row) = abs(delta) ./ scale;
    end
end

sumNear = sumRelative < opts.nearDetuningRelativeTolerance;
diffNear = diffRelative < opts.nearDetuningRelativeTolerance;
diagnostics.triadSum = table(sumI, sumJ, k(sumI).', k(sumJ).', ...
    sumTargetK, nondimensional_kd(sumTargetK, h), sumDelta, ...
    sumDelta ./ omegaP, ...
    sumRelative, sumNear, 'VariableNames', {'i', 'j', 'ki', 'kj', ...
    'targetK', 'targetKd', 'delta3', 'delta3OverOmegaP', ...
    'relativeDetuning', 'nearDetuning'});
diagnostics.triadDifference = table(diffI, diffJ, k(diffI).', ...
    k(diffJ).', diffTargetK, nondimensional_kd(diffTargetK, h), diffDelta, ...
    diffDelta ./ omegaP, diffRelative, diffNear, 'VariableNames', ...
    {'i', 'j', 'ki', 'kj', 'targetK', 'targetKd', 'delta3', ...
    'delta3OverOmegaP', 'relativeDetuning', 'nearDetuning'});

numQuartets = N.^3;
quartetI = zeros(numQuartets, 1);
quartetJ = zeros(numQuartets, 1);
quartetL = zeros(numQuartets, 1);
quartetK = zeros(numQuartets, 1);
quartetOmega = zeros(numQuartets, 1);
quartetOmegaK = zeros(numQuartets, 1);
deltaMinus = zeros(numQuartets, 1);
deltaPlus = zeros(numQuartets, 1);
nearestDelta = zeros(numQuartets, 1);
relativeNearest = zeros(numQuartets, 1);
relativeBeta = zeros(numQuartets, 1);
exactCollision = false(numQuartets, 1);
nearCollision = false(numQuartets, 1);
zeroTarget = false(numQuartets, 1);
lowTargetKd = false(numQuartets, 1);
kind = strings(numQuartets, 1);
row = 0;
for i = 1:N
    for j = 1:N
        for ell = 1:N
            row = row + 1;
            targetK = k(i) + k(j) - k(ell);
            combinationOmega = omega(i) + omega(j) - omega(ell);
            targetOmega = gravity_omega(abs(targetK), h, g);
            minusFactor = combinationOmega - targetOmega;
            plusFactor = combinationOmega + targetOmega;
            frequencyScale = abs(combinationOmega) + targetOmega;
            if frequencyScale == 0
                nearest = 0;
                relative = 0;
                betaRelative = 0;
            else
                if abs(minusFactor) <= abs(plusFactor)
                    nearest = minusFactor;
                else
                    nearest = plusFactor;
                end
                relative = abs(nearest) ./ frequencyScale;
                betaRelative = abs(minusFactor .* plusFactor) ./ ...
                    frequencyScale.^2;
            end

            isExactCollision = (i == ell) || (j == ell);
            collisionDistance = min(abs(k(i) - k(ell)), ...
                abs(k(j) - k(ell)));
            isNearCollision = ~isExactCollision;
            if isNearCollision
                isNearCollision = collisionDistance <= nearCollisionWidth;
            end
            isZeroTarget = abs(targetK) <= zeroKTolerance;

            quartetI(row) = i;
            quartetJ(row) = j;
            quartetL(row) = ell;
            quartetK(row) = targetK;
            quartetOmega(row) = combinationOmega;
            quartetOmegaK(row) = targetOmega;
            deltaMinus(row) = minusFactor;
            deltaPlus(row) = plusFactor;
            nearestDelta(row) = nearest;
            relativeNearest(row) = relative;
            relativeBeta(row) = betaRelative;
            exactCollision(row) = isExactCollision;
            nearCollision(row) = isNearCollision;
            zeroTarget(row) = isZeroTarget;
            targetKd = nondimensional_kd(abs(targetK), h);
            lowTargetKd(row) = targetKd < ...
                opts.lowTargetKdThreshold;

            if i == j && j == ell
                kind(row) = "self_collision";
            elseif isExactCollision
                kind(row) = "cross_collision";
            elseif i == j
                kind(row) = "repeated_off_diagonal";
            else
                kind(row) = "all_distinct_off_diagonal";
            end
        end
    end
end

nearDetuning = relativeNearest < opts.nearDetuningRelativeTolerance;
nonDiagonalUsable = ~exactCollision & ~nearCollision & ~zeroTarget;
diagnostics.quartet = table(quartetI, quartetJ, quartetL, ...
    k(quartetI).', k(quartetJ).', k(quartetL).', quartetK, ...
    nondimensional_kd(abs(quartetK), h), quartetOmega, quartetOmegaK, ...
    deltaMinus, ...
    deltaPlus, nearestDelta, nearestDelta ./ omegaP, relativeNearest, ...
    relativeBeta, exactCollision, nearCollision, zeroTarget, lowTargetKd, ...
    nearDetuning, nonDiagonalUsable, kind, 'VariableNames', {'i', 'j', ...
    'ell', 'ki', 'kj', 'kell', 'targetK', 'absTargetKd', ...
    'combinationOmega', 'targetOmega', 'delta4Minus', 'delta4Plus', ...
    'nearestDelta4', 'nearestDelta4OverOmegaP', 'relativeDetuning', ...
    'relativeBeta', 'exactCollision', 'nearCollision', 'zeroTarget', ...
    'lowTargetKd', 'nearDetuning', 'nonDiagonalUsable', 'kind'});

diagnostics.metadata.g = g;
diagnostics.metadata.h = h;
diagnostics.metadata.kp = opts.kp;
diagnostics.metadata.kpDepth = opts.kp .* h;
diagnostics.metadata.omegaP = omegaP;
diagnostics.metadata.primaryK = k;
diagnostics.metadata.primaryOmega = omega;
diagnostics.metadata.options = opts;
end

function omega = gravity_omega(k, h, g)
if isinf(h)
    omega = sqrt(g .* abs(k));
else
    omega = sqrt(g .* abs(k) .* tanh(abs(k) .* h));
end
omega(abs(k) == 0) = 0;
end

function kd = nondimensional_kd(k, h)
if isinf(h)
    kd = inf(size(k));
    kd(abs(k) == 0) = 0;
else
    kd = abs(k) .* h;
end
end

function opts = apply_option_defaults(opts, k)
defaults = struct( ...
    'kp', median(k), ...
    'zeroKRelativeTolerance', 1e-12, ...
    'nearCollisionRelativeWidth', 0, ...
    'lowTargetKdThreshold', 0.6, ...
    'minimumKpDepth', 0.6, ...
    'nearDetuningRelativeTolerance', 1e-3);
names = fieldnames(defaults);
for nameIndex = 1:numel(names)
    name = names{nameIndex};
    if ~isfield(opts, name) || isempty(opts.(name))
        opts.(name) = defaults.(name);
    end
end
validateattributes(opts.kp, {'double'}, ...
    {'scalar', 'finite', 'positive'}, mfilename, 'opts.kp');
nonnegativeOptions = {'zeroKRelativeTolerance', ...
    'nearCollisionRelativeWidth', 'lowTargetKdThreshold', ...
    'minimumKpDepth', 'nearDetuningRelativeTolerance'};
for optionIndex = 1:numel(nonnegativeOptions)
    name = nonnegativeOptions{optionIndex};
    validateattributes(opts.(name), {'double'}, ...
        {'scalar', 'finite', 'nonnegative'}, mfilename, ['opts.', name]);
end
end
