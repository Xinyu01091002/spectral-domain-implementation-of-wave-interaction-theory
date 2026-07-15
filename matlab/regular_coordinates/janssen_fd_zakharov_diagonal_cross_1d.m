function result = ...
    janssen_fd_zakharov_diagonal_cross_1d(kTarget, kAction, g, h)
%JANSSEN_FD_ZAKHAROV_DIAGONAL_CROSS_1D Strict-1-D modulated T limit.
%   Compute the collinear modulation-path collision limit of the finite-
%   depth Zakharov kernel for two distinct positive modes. Two independent
%   momentum-preserving paths and both C/D placements are extrapolated.
%   Symmetric +/- epsilon samples remove the leading odd path error.
%
%   This limit includes the induced mean-motion contact sector.  It is not
%   the zero-current periodic Stokes kernel; use
%   JANSSEN_FD_ZAKHAROV_TRIVIAL_REGULAR_1D for that gauge.  The sampled
%   collinear paths agree numerically, but no claim of 2-D path uniqueness
%   is made.  Path/placement differences are retained as audit fields.

assert(all(isfinite([kTarget, kAction])) && ...
    all([kTarget, kAction] > 0) && kTarget ~= kAction, ...
    'janssen_fd_diagonal_T:scope', ...
    'The cross-action limit requires distinct positive wavenumbers.');
assert(isscalar(g) && isfinite(g) && g > 0 && ...
    isscalar(h) && isreal(h) && h > 0 && ~isnan(h), ...
    'janssen_fd_diagonal_T:parameters', ...
    'g and h must be positive scalars.');

scale = max([kTarget, kAction, 1]);
epsilon = scale .* [1e-3, 5e-4, 2.5e-4, 1.25e-4];
placementOne = extrapolate_placement( ...
    kTarget, kAction, kTarget, kAction, epsilon, g, h);
placementTwo = extrapolate_placement( ...
    kTarget, kAction, kAction, kTarget, epsilon, g, h);
values = [placementOne.pathOneLimit, placementOne.pathTwoLimit, ...
    placementTwo.pathOneLimit, placementTwo.pathTwoLimit];
result.value = mean(values);
result.pathSpread = max(values) - min(values);
result.relativePathSpread = result.pathSpread ./ max(abs(result.value), eps);
result.placementOne = placementOne;
result.placementTwo = placementTwo;
result.epsilon = epsilon;
result.kTarget = kTarget;
result.kAction = kAction;
result.depth = h;
result.method = ...
    "two_paths_two_placements_symmetric_epsilon_quadratic_extrapolation";
result.coordinateFinitePartUsed = false;
result.gauge = "strict_1d_modulation_with_induced_mean_motion";
result.twoDimensionalPathUniquenessClaimed = false;
assert(isfinite(result.value) && result.relativePathSpread < 2e-6, ...
    'janssen_fd_diagonal_T:pathAgreement', ...
    'The physical diagonal T limit is not path/placement independent.');
end

function result = extrapolate_placement( ...
    kA, kB, kC, kD, epsilon, g, h)
pathOne = zeros(size(epsilon));
pathTwo = zeros(size(epsilon));
for index = 1:numel(epsilon)
    e = epsilon(index);
    plus = janssen_finite_depth_t_1d( ...
        kA + e, kB - e, kC, kD, g, h);
    minus = janssen_finite_depth_t_1d( ...
        kA - e, kB + e, kC, kD, g, h);
    pathOne(index) = 0.5 .* (plus.value + minus.value);

    % Choose between two momentum-preserving transverse paths.  One may
    % leave an internal action collision exact for a given C/D placement;
    % the finite candidate is the path that breaks both zero differences.
    plusA = janssen_finite_depth_t_1d( ...
        kA + e, kB, kC, kD + e, g, h);
    minusA = janssen_finite_depth_t_1d( ...
        kA - e, kB, kC, kD - e, g, h);
    candidateA = 0.5 .* (plusA.value + minusA.value);
    plusB = janssen_finite_depth_t_1d( ...
        kA + e, kB, kC + e, kD, g, h);
    minusB = janssen_finite_depth_t_1d( ...
        kA - e, kB, kC - e, kD, g, h);
    candidateB = 0.5 .* (plusB.value + minusB.value);
    if isfinite(candidateA)
        pathTwo(index) = candidateA;
    else
        pathTwo(index) = candidateB;
    end
end
x = epsilon .^ 2;
pathOneFit = polyfit(x, pathOne, 2);
pathTwoFit = polyfit(x, pathTwo, 2);
result.pathOneSamples = pathOne;
result.pathTwoSamples = pathTwo;
result.pathOneLimit = pathOneFit(end);
result.pathTwoLimit = pathTwoFit(end);
end
