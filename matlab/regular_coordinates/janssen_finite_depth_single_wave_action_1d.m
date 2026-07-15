function result = janssen_finite_depth_single_wave_action_1d(k, g, h)
%JANSSEN_FINITE_DEPTH_SINGLE_WAVE_ACTION_1D Janssen A13--A17 self action.
%   Returns the cubic first-harmonic surface coefficients for one positive
%   unidirectional wave in Janssen's finite-depth narrow-band convention.
%   The elevation result is A17's gamma.  The surface-potential result is
%   obtained from the same A13--A17 mean/set-down and nonlinear-frequency
%   convention by expanding the kinematic boundary condition at z=eta.
%
%   With c the physical complex linear elevation amplitude,
%
%     dEta = etaSelf*c*|c|^2,
%     dPsi = -1i*phiSSelf*c*|c|^2.
%
%   This function is only the isolated self atom.  It does not define the
%   finite-depth cross-action collision, whose zero-difference mean-mode
%   sector requires a separate canonical/mean-flow gauge.  This scalar
%   primitive does not know the spectrum peak k_p, so the project gate
%   k_p*d>=0.6 belongs to a calling catalogue or field wrapper.  Individual
%   low-k components are therefore not rejected here.

assert(isscalar(k) && isreal(k) && isfinite(k) && k > 0, ...
    'janssen_finite_depth_single_action:wavenumber', ...
    'k must be a finite positive scalar.');
assert(isscalar(g) && isreal(g) && isfinite(g) && g > 0, ...
    'janssen_finite_depth_single_action:gravity', ...
    'g must be a finite positive scalar.');
validDepth = isscalar(h) && isreal(h) && h > 0 && ~isnan(h);
assert(validDepth, ...
    'janssen_finite_depth_single_action:depth', ...
    'h must be a positive real scalar or Inf.');

if isinf(h)
    x = inf;
    depthFactor = 1;
    omega = sqrt(g * k);
    phaseSpeed = omega / k;
    groupSpeed = phaseSpeed / 2;
    shallowSpeedSquared = inf;
    meanSetdown = 0;
    zakharovSelf = k^3;
else
    x = k * h;
    depthFactor = tanh(x);
    omega = sqrt(g * k * depthFactor);
    phaseSpeed = omega / k;
    groupSpeed = phaseSpeed / 2 * (1 + 2 * x / sinh(2 * x));
    shallowSpeedSquared = g * h;
    meanSetdown = -k / 4 * shallowSpeedSquared / ...
        (shallowSpeedSquared - groupSpeed^2) * ...
        (2 * (1 - depthFactor^2) / depthFactor + 1 / x);
    zakharovSelf = k^3 * ( ...
        (9 * depthFactor^4 - 10 * depthFactor^2 + 9) / ...
        (8 * depthFactor^3) ...
        - 1 / x * ((2 * groupSpeed - phaseSpeed / 2)^2 / ...
        (shallowSpeedSquared - groupSpeed^2) + 1));
end

alpha = k * (3 - depthFactor^2) / (4 * depthFactor^3);
etaSelf = -alpha^2 / 2;
nonlinearFrequency = g * zakharovSelf / (2 * omega);
q1 = k * depthFactor;
q2 = 2 * k * tanh(2 * x);
u1 = g / omega;
u2 = (2 * omega * alpha - k^2 * u1) / q2;
phiSSelf = (omega * etaSelf + nonlinearFrequency) / q1 ...
    + u1 * meanSetdown * (q1 - k^2 / q1) ...
    - u1 * alpha / 2 * (q1 + k^2 / q1) ...
    - u1 * k^2 / 4 ...
    + u2 * (q2 / 2 - k^2 / q1);

result.k = k;
result.depth = h;
result.kDepth = x;
result.omega = omega;
result.phaseSpeed = phaseSpeed;
result.groupSpeed = groupSpeed;
result.shallowSpeedSquared = shallowSpeedSquared;
result.alpha = alpha;
result.meanSetdown = meanSetdown;
result.zakharovSelf = zakharovSelf;
result.nonlinearFrequency = nonlinearFrequency;
result.etaSelf = etaSelf;
result.phiSSelf = phiSSelf;
result.gauge = "janssen_A13_A17_induced_mean_narrowband";
result.scope = "single_wave_self_atom_only";
result.depthGatePolicy = "caller_supplies_global_kp_depth_gate";
result.crossActionPolicy = "not_defined_requires_zero_mode_gauge";
end
