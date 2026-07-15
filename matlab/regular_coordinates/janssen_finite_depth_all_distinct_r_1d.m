function result = ...
    janssen_finite_depth_all_distinct_r_1d(kA, kB, kC, g, h)
%JANSSEN_FINITE_DEPTH_ALL_DISTINCT_R_1D Regular R_h for k_A+k_B-k_C.
%   This is the finite-depth, non-diagonal all-distinct one-conjugate
%   Janssen reconstruction at t=0.  It evaluates the continuous lambda=0
%   B^(2) representative and B^(3), but does not select a target free-wave
%   coordinate or divide by the four-wave detuning.

janssen_finite_depth_assert_scalar_wavenumbers_1d(kA, kB, kC);
positiveDistinct = all([kA, kB, kC] > 0) && ...
    numel(unique([kA, kB, kC])) == 3;
assert(positiveDistinct, ...
    'janssen_finite_depth_all_distinct:scope', ...
    'The all-distinct gate requires three distinct positive primaries.');

result.target = kA + kB - kC;
assert(abs(result.target) >= 1e-12, ...
    'janssen_finite_depth_all_distinct:zeroTarget', ...
    'K=0 is outside the gravity-wave oscillator gate.');
result.b2 = janssen_finite_depth_b2_1d( ...
    result.target, kC, kA, kB, g, h);
result.b3 = janssen_finite_depth_b3_1d( ...
    -result.target, kA, kB, kC, g, h);

omega = @(k) janssen_finite_depth_omega_1d(k, g, h);
f = @(k) sqrt(omega(k) ./ (2 .* g));
linearH = @(k) sqrt(g ./ (2 .* omega(k)));
fProduct = f(kA) .* f(kB) .* f(kC);
result.eta = f(result.target) .* ...
    (result.b2.value + result.b3.value) ./ (2 .* fProduct);
result.phiS = linearH(result.target) .* ...
    (result.b2.value - result.b3.value) ./ (2 .* fProduct);
result.gauge = "lambda_zero_continuous";
result.scope = "nonzero_off_diagonal_all_distinct_t0";
end
