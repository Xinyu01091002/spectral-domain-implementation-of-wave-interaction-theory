function result = janssen_finite_depth_action_outer_laurent_1d( ...
    kTarget, g, h)
%JANSSEN_FINITE_DEPTH_ACTION_OUTER_LAURENT_1D Pole and finite part.
%   Return the epsilon-free one-placement Laurent data of the exact-label
%   finite-depth Janssen cross-action surface kernels as kAction approaches
%   kTarget through the outer family,
%
%     Gamma(kTarget,kAction)
%       = residue/(kAction-kTarget) + finitePart + O(kAction-kTarget).
%
%   The B^(2) pole is evaluated in cancellation-free factored form and its
%   derivative is analytic.  The combined B^(3) zero-mode product is taken
%   before evaluation, so neither numerical epsilon nor 0*Inf appears.
%   A complete cross contribution contains two ordered placements and must
%   multiply the returned coefficients by two.  The finite part is for PV
%   singularity subtraction; it is not the independent A17 self atom.

outer = janssen_finite_depth_action_outer_residue_1d(kTarget, g, h);
if isinf(h)
    omega = sqrt(g .* kTarget);
    result.etaResidueOnePlacement = 0;
    result.phiSResidueOnePlacement = 0;
    result.etaFinitePartOnePlacement = -kTarget.^2 ./ 8;
    result.phiSFinitePartOnePlacement = ...
        -3 .* kTarget .* omega ./ 8;
    result.b2Residue = 0;
    result.b2FinitePart = ...
        -kTarget.^2 .* omega ./ (2 .* g);
    result.b3FinitePart = ...
        kTarget.^2 .* omega ./ (4 .* g);
    result.placementMultiplicity = 2;
    result.limitVariable = "kAction_minus_kTarget";
    result.selfPolicy = "independent_A17_for_true_discrete_atom_only";
    result.depth = h;
    return;
end

p = kTarget;
x = p .* h;
tanhX = tanh(x);
sechSquared = max(0, 1 - tanhX.^2);
omega = janssen_finite_depth_omega_1d(p, g, h);
c0 = outer.longWaveSpeed;
v = outer.groupVelocity;
aLong = outer.longA;
dLong = outer.longD;
speedGap = outer.speedGap;

xFactor = aLong .* v + c0 .* dLong;
yFactor = aLong .* c0 + dLong .* v;
vPrime = (g .* h .* sechSquared .* (1 - x .* tanhX) ...
    - v.^2) ./ omega;
aPrime = aLong .* (2 ./ p - 2 .* h .* tanhX - v ./ omega);
dPrime = dLong ./ p;
xPrime = aPrime .* v + aLong .* vPrime + c0 .* dPrime;
yPrime = c0 .* aPrime + dPrime .* v + dLong .* vPrime;
r2Prime = (xPrime .* yFactor + xFactor .* yPrime) ./ ...
    (8 .* speedGap.^2) + ...
    xFactor .* yFactor .* v .* vPrime ./ (2 .* speedGap.^3);

a1Double = janssen_finite_depth_a1_1d(2 .* p, p, p, g, h);
a3Double = janssen_finite_depth_a3_1d(-2 .* p, p, p, g, h);
b2FinitePart = r2Prime ./ 2 - a1Double.^2 + a3Double.^2;

lambdaZero = aLong .* (c0 .* aLong + v .* dLong) ./ ...
    (16 .* speedGap);
z3FinitePart = 2 .* ( ...
    janssen_finite_depth_vminus_1d(-p, p, -2 .* p, g, h) .* ...
        a3Double + ...
    janssen_finite_depth_vminus_1d(p, -p, 2 .* p, g, h) .* ...
        a1Double + ...
    2 .* lambdaZero);
w1Self = janssen_finite_depth_w1_1d(p, p, p, -p, g, h);
b3FinitePart = -(z3FinitePart + 3 .* w1Self) ./ (2 .* omega);

r2 = outer.b2;
etaFinitePart = g ./ (2 .* omega) .* ( ...
    b2FinitePart + b3FinitePart - v ./ omega .* r2);
phiSFinitePart = g.^2 ./ (2 .* omega.^2) .* ( ...
    b2FinitePart - b3FinitePart - v ./ omega .* r2);

allValues = [r2Prime, b2FinitePart, b3FinitePart, ...
    etaFinitePart, phiSFinitePart];
assert(all(isfinite(allValues)), ...
    'janssen_finite_depth_action_outer_laurent:nonfinite', ...
    'The analytic outer Laurent finite part is not finite.');

result.etaResidueOnePlacement = outer.etaOnePlacement;
result.phiSResidueOnePlacement = outer.phiSOnePlacement;
result.etaFinitePartOnePlacement = etaFinitePart;
result.phiSFinitePartOnePlacement = phiSFinitePart;
result.b2Residue = r2;
result.b2ResidueDerivative = r2Prime;
result.b2FinitePart = b2FinitePart;
result.b3FinitePart = b3FinitePart;
result.b3Residue = 0;
result.placementMultiplicity = 2;
result.limitVariable = "kAction_minus_kTarget";
result.selfPolicy = "independent_A17_for_true_discrete_atom_only";
result.depth = h;
result.lambdaZero = lambdaZero;
result.z3FinitePart = z3FinitePart;
end
