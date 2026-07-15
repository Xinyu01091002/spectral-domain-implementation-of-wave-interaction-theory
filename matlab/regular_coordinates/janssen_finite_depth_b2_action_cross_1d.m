function result = ...
    janssen_finite_depth_b2_action_cross_1d(kPrimary, kAction, g, h)
%JANSSEN_FINITE_DEPTH_B2_ACTION_CROSS_1D Exact-label B^(2) action kernel.
%   Evaluate Janssen's Appendix-A11 lambda=0 representative at the exact
%   action labels B^(2)_{p,q,q,p}, for distinct positive 1-D modes p and q.
%   The formally undefined third and fourth A11 terms are identical with
%   opposite signs at these labels and are cancelled algebraically before
%   any zero-wavenumber A^(1) coefficient is evaluated.  The remaining
%   exact-label expression is
%
%     A1(q,p,q-p)^2 - A1(p,q,p-q)^2
%       - A1(p+q,p,q)^2 + A3(-p-q,p,q)^2.
%
%   This scalar primitive does not evaluate a numerical collision limit,
%   select a Cauchy-principal-value quadrature, define the p=q self atom,
%   or resolve the separate B^(3) zero-mode gauge.  It also has no global
%   peak-wavenumber input: the project gate k_p*d>=0.6 belongs in the
%   catalogue/wrapper that knows k_p, not on either component argument.

janssen_finite_depth_assert_scalar_wavenumbers_1d(kPrimary, kAction);
assert(kPrimary > 0 && kAction > 0 && kPrimary ~= kAction, ...
    'janssen_finite_depth_b2_action_cross:scope', ...
    'The action cross kernel requires distinct positive wavenumbers.');
assert(isscalar(g) && isreal(g) && isfinite(g) && g > 0, ...
    'janssen_finite_depth_b2_action_cross:gravity', ...
    'g must be a finite positive scalar.');
validDepth = isscalar(h) && isreal(h) && h > 0 && ~isnan(h);
assert(validDepth, ...
    'janssen_finite_depth_b2_action_cross:depth', ...
    'h must be a positive real scalar or Inf.');

a1 = @(p, q, r) janssen_finite_depth_a1_1d(p, q, r, g, h);
a3 = @(p, q, r) janssen_finite_depth_a3_1d(p, q, r, g, h);
result.a1ActionForward = a1( ...
    kAction, kPrimary, kAction - kPrimary);
result.a1ActionReverse = a1( ...
    kPrimary, kAction, kPrimary - kAction);
result.a1Sum = a1( ...
    kPrimary + kAction, kPrimary, kAction);
result.a3Sum = a3( ...
    -kPrimary - kAction, kPrimary, kAction);
result.terms = [ ...
    result.a1ActionForward.^2, ...
    -result.a1ActionReverse.^2, ...
    -result.a1Sum.^2, ...
    result.a3Sum.^2 ...
    ];
result.exchangeOdd = sum(result.terms(1:2));
result.exchangeEven = sum(result.terms(3:4));
result.value = result.exchangeOdd + result.exchangeEven;

result.kPrimary = kPrimary;
result.kAction = kAction;
result.depth = h;
result.kPrimaryDepth = kPrimary * h;
result.momentumResidual = kPrimary + kAction - kAction - kPrimary;
result.zeroModeTermsCancelled = true;
result.cancelledA11Terms = [3, 4];
result.gauge = "A11_lambda_zero_exact_action_labels";
result.scope = "distinct_positive_cross_action_only";
result.globalDepthGate = "caller_must_enforce_kp_depth_at_least_0p6";
result.selfPolicy = "not_defined_use_analytic_self_atom";
result.pvPolicy = "not_selected_by_scalar_kernel";
result.b3Policy = "not_defined_requires_zero_mode_gauge";
end
