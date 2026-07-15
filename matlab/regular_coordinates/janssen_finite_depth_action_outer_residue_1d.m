function result = janssen_finite_depth_action_outer_residue_1d( ...
    kTarget, g, h)
%JANSSEN_FINITE_DEPTH_ACTION_OUTER_RESIDUE_1D Cross-action pole residue.
%   Return the epsilon-free Laurent residues of one ordered Janssen
%   cross-action placement as kAction approaches kTarget from the outer
%   exact-label family,
%
%     Gamma(kTarget,kAction)
%       = residue/(kAction-kTarget) + finitePart + O(kAction-kTarget).
%
%   Only B^(2) contributes to the pole; the combined B^(3) action kernel
%   has zero residue.  A complete cross-action contribution has two
%   ordered placements and therefore twice the residues returned here.
%   The formula is a continuous-density principal-value primitive, not a
%   replacement for the independent A17 self atom.

janssen_finite_depth_assert_scalar_wavenumbers_1d(kTarget);
assert(isreal(kTarget) && isfinite(kTarget) && kTarget > 0, ...
    'janssen_finite_depth_action_outer_residue:scope', ...
    'kTarget must be a finite positive scalar.');
assert(isscalar(g) && isreal(g) && isfinite(g) && g > 0, ...
    'janssen_finite_depth_action_outer_residue:gravity', ...
    'g must be a finite positive scalar.');
validDepth = isscalar(h) && isreal(h) && h > 0 && ~isnan(h);
assert(validDepth, ...
    'janssen_finite_depth_action_outer_residue:depth', ...
    'h must be a positive scalar or Inf.');

if isinf(h)
    result.etaOnePlacement = 0;
    result.phiSOnePlacement = 0;
    result.b2 = 0;
    result.b3 = 0;
    result.placementMultiplicity = 2;
    result.limitVariable = "kAction_minus_kTarget";
    result.selfPolicy = "independent_A17_for_true_discrete_atom_only";
    result.depth = h;
    return;
end

p = kTarget;
c0 = sqrt(g .* h);
tanhPh = tanh(p .* h);
sechSquared = max(0, 1 - tanhPh.^2);
omega = sqrt(g .* p .* tanhPh);
groupVelocity = g .* (tanhPh + p .* h .* sechSquared) ./ ...
    (2 .* omega);
longA = p.^2 .* sechSquared .* sqrt(g .* c0) ./ omega;
longD = 2 .* p .* sqrt(g ./ c0);
speedGap = c0.^2 - groupVelocity.^2;
assert(isfinite(speedGap) && speedGap > 0, ...
    'janssen_finite_depth_action_outer_residue:longWaveGap', ...
    'The finite-depth long-wave/group-velocity gap must be positive.');

factoredNumerator = ...
    (longA .* groupVelocity + longD .* c0) .* ...
    (longA .* c0 + longD .* groupVelocity);
b2Residue = factoredNumerator ./ (8 .* speedGap.^2);
etaResidue = g .* factoredNumerator ./ ...
    (16 .* omega .* speedGap.^2);
phiSResidue = g.^2 .* factoredNumerator ./ ...
    (16 .* omega.^2 .* speedGap.^2);

assert(all(isfinite([b2Residue, etaResidue, phiSResidue])) && ...
    all([b2Residue, etaResidue, phiSResidue] >= 0), ...
    'janssen_finite_depth_action_outer_residue:nonfinite', ...
    'The analytic outer residue is not finite and nonnegative.');

result.etaOnePlacement = etaResidue;
result.phiSOnePlacement = phiSResidue;
result.b2 = b2Residue;
result.b3 = 0;
result.placementMultiplicity = 2;
result.limitVariable = "kAction_minus_kTarget";
result.selfPolicy = "independent_A17_for_true_discrete_atom_only";
result.depth = h;
result.longWaveSpeed = c0;
result.groupVelocity = groupVelocity;
result.longA = longA;
result.longD = longD;
result.speedGap = speedGap;
end
