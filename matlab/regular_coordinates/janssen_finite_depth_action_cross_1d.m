function result = janssen_finite_depth_action_cross_1d( ...
    kTarget, kAction, g, h)
%JANSSEN_FINITE_DEPTH_ACTION_CROSS_1D One-placement surface cross action.
%   Combine the exact-label finite-depth Janssen B2 and B3 action kernels
%   for distinct positive unidirectional target and action modes.  For one
%   ordered placement cTarget*|cAction|^2, the physical surface kernels are
%
%     GammaEta = g*(B2+B3)/(2*omegaAction),
%     GammaPhiS = g^2*(B2-B3)/(2*omegaTarget*omegaAction).
%
%   A distinct cross action has two placements in the complete ordered
%   triple sum.  This scalar primitive returns exactly one placement and
%   does not apply that factor two.  The self collision kTarget=kAction is
%   not a cross action; use JANSSEN_FINITE_DEPTH_SINGLE_WAVE_ACTION_1D.
%
%   The primitive validates h>0, including h=Inf, but does not impose a
%   component k*h cutoff.  A caller that knows the spectrum peak k_p must
%   enforce the project-level gate k_p*h>=0.6.

janssen_finite_depth_assert_scalar_wavenumbers_1d(kTarget, kAction);
positiveModes = kTarget > 0 && kAction > 0;
assert(positiveModes, ...
    'janssen_finite_depth_action_cross:scope', ...
    'Target and action wavenumbers must be positive.');
assert(kTarget ~= kAction, ...
    'janssen_finite_depth_action_cross:self', ...
    ['The cross-action primitive requires distinct modes; use ', ...
    'janssen_finite_depth_single_wave_action_1d for the self atom.']);
assert(isscalar(g) && isreal(g) && isfinite(g) && g > 0, ...
    'janssen_finite_depth_action_cross:gravity', ...
    'g must be a finite positive scalar.');
validDepth = isscalar(h) && isreal(h) && h > 0 && ~isnan(h);
assert(validDepth, ...
    'janssen_finite_depth_action_cross:depth', ...
    'h must be a positive real scalar or Inf.');

b2 = janssen_finite_depth_b2_action_cross_1d( ...
    kTarget, kAction, g, h);
b3 = janssen_finite_depth_b3_action_cross_1d( ...
    kTarget, kAction, g, h);
omegaTarget = janssen_finite_depth_omega_1d(kTarget, g, h);
omegaAction = janssen_finite_depth_omega_1d(kAction, g, h);
gammaEta = g .* (b2.value + b3.value) ./ (2 .* omegaAction);
gammaPhiS = g.^2 .* (b2.value - b3.value) ./ ...
    (2 .* omegaTarget .* omegaAction);

result.gammaEta = gammaEta;
result.gammaPhiS = gammaPhiS;
result.etaOnePlacement = gammaEta;
result.phiSOnePlacement = gammaPhiS;
result.b2 = b2;
result.b3 = b3;
result.omegaTarget = omegaTarget;
result.omegaAction = omegaAction;
result.kTarget = kTarget;
result.kAction = kAction;
result.depth = h;
result.placementMultiplicity = 1;
result.normalization = ...
    "one_ordered_placement_cTarget_abs_cAction_squared";
result.scope = "distinct_positive_cross_action_only";
result.depthGatePolicy = "caller_supplies_global_kp_depth_gate";
result.selfPolicy = "use_janssen_finite_depth_single_wave_action_1d";
end
