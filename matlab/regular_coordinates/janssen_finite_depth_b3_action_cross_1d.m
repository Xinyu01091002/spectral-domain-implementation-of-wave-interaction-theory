function result = ...
    janssen_finite_depth_b3_action_cross_1d(ki, kj, g, h)
%JANSSEN_FINITE_DEPTH_B3_ACTION_CROSS_1D Epsilon-free cross action B3.
%   Evaluates the exact zero-mode combination in
%   B3(-ki,ki,kj,kj), for distinct positive one-dimensional modes.  The
%   individually indeterminate Z3 terms are combined analytically before
%   evaluation; no numerical epsilon, cutoff, or clamp is used.
%
%   A scalar interaction has no knowledge of the spectrum's global peak
%   k_p.  It therefore validates only h>0; the project gate k_p*h>=0.6 is
%   applied by the spectrum-level catalogue/wrapper using an explicit k_p.
%   At h=Inf the exact deep-water limit Lambda0=0 is selected before any
%   Inf*0 expression is formed.

janssen_finite_depth_assert_scalar_wavenumbers_1d(ki, kj);
assert(ki > 0 && kj > 0 && ki ~= kj, ...
    'janssen_finite_depth_b3_action_cross:scope', ...
    'The cross-action gate requires distinct positive wavenumbers.');
assert(isscalar(g) && isreal(g) && isfinite(g) && g > 0, ...
    'janssen_finite_depth_b3_action_cross:gravity', ...
    'g must be a finite positive scalar.');
validDepth = isscalar(h) && isreal(h) && h > 0 && ~isnan(h);
assert(validDepth, ...
    'janssen_finite_depth_b3_action_cross:depth', ...
    'The scalar cross-action kernel requires h>0.');

omegaI = janssen_finite_depth_omega_1d(ki, g, h);
omegaJ = janssen_finite_depth_omega_1d(kj, g, h);
if isinf(h)
    % Analytic h->Inf values.  In particular, do not evaluate
    % sech^2(kh)*sqrt(g*sqrt(gh)) or h*sech^2(kh).
    cLong = inf;
    sech2I = 0;
    sech2J = 0;
    zeroModeAi = 0;
    zeroModeAj = 0;
    zeroModeDj = 0;
    groupVelocityJ = g ./ (2 .* omegaJ);
    lambda0 = 0;
else
    xI = ki .* h;
    xJ = kj .* h;
    sech2I = stable_sech_squared(xI);
    sech2J = stable_sech_squared(xJ);
    cLong = sqrt(g .* h);
    zeroModeAi = ki.^2 .* sech2I .* sqrt(g .* cLong) ./ omegaI;
    zeroModeAj = kj.^2 .* sech2J .* sqrt(g .* cLong) ./ omegaJ;
    zeroModeDj = 2 .* kj .* sqrt(g ./ cLong);
    groupVelocityJ = g .* (tanh(xJ) + xJ .* sech2J) ./ ...
        (2 .* omegaJ);
    lambdaDenominator = 16 .* ...
        (cLong.^2 - groupVelocityJ.^2);
    lambda0 = zeroModeAi .* ...
        (cLong .* zeroModeAj + groupVelocityJ .* zeroModeDj) ./ ...
        lambdaDenominator;
end

vMinus = @(a, b, c) ...
    janssen_finite_depth_vminus_1d(a, b, c, g, h);
vPlus = @(a, b, c) ...
    janssen_finite_depth_vplus_1d(a, b, c, g, h);
a1 = @(a, b, c) janssen_finite_depth_a1_1d(a, b, c, g, h);
a3 = @(a, b, c) janssen_finite_depth_a3_1d(a, b, c, g, h);

ordinaryTerms = [ ...
    vMinus(-ki, kj, -ki-kj) .* a3(-ki-kj, ki, kj), ...
    -vMinus(kj-ki, -ki, kj) .* a1(kj, ki, kj-ki), ...
    vMinus(kj, -ki, kj+ki) .* a1(ki+kj, ki, kj), ...
    -vPlus(-ki, kj, ki-kj) .* a1(ki, kj, ki-kj) ...
    ];
z3Action = 2 .* (sum(ordinaryTerms, 2) + lambda0);
[w1Value, w1Terms] = janssen_finite_depth_w1_1d( ...
    kj, kj, ki, -ki, g, h);
denominator = 2 .* omegaI;
value = -(z3Action + 3 .* w1Value) ./ denominator;

result.value = value;
result.z3Action = z3Action;
result.ordinaryTerms = ordinaryTerms;
result.lambda0 = lambda0;
result.w1 = w1Value;
result.w1Terms = w1Terms;
result.denominator = denominator;
result.cLong = cLong;
result.sech2I = sech2I;
result.sech2J = sech2J;
result.zeroModeAi = zeroModeAi;
result.zeroModeAj = zeroModeAj;
result.zeroModeDj = zeroModeDj;
result.groupVelocityJ = groupVelocityJ;
result.ki = ki;
result.kj = kj;
result.depth = h;
result.method = "epsilon_free_analytic_zero_mode_limit";
result.scope = "finite_depth_cross_action_distinct_modes";
end

function value = stable_sech_squared(x)
% Evaluate sech(x)^2 without forming cosh(x), which overflows for large x.
decay = exp(-2 .* x);
value = 4 .* decay ./ (1 + decay).^2;
end
