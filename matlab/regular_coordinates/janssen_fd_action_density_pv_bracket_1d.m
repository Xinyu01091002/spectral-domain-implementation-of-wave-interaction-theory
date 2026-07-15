function result = janssen_fd_action_density_pv_bracket_1d( ...
    kTarget, actionDensity, kNodes, supportBounds, g, h)
%JANSSEN_FD_ACTION_DENSITY_PV_BRACKET_1D One-target continuous PV.
%   Evaluate the full two-placement finite-depth Janssen cross-action
%   bracket for one target p on a uniform cell-centred action-density grid,
%
%     I_eta(p) = 2 PV int GammaEtaOne(p,q) S(q) dq,
%     I_phi(p) = 2 PV int GammaPhiOne(p,q) S(q) dq.
%
%   The analytic Laurent residue is subtracted before midpoint quadrature,
%   its logarithmic principal value is restored exactly, and the target
%   cell uses the analytic finite part plus a second-order density slope.
%   No numerical epsilon is used.  This is a continuous-density primitive:
%   the independent A17 Dirac-atom self term is deliberately absent.

kNodes = kNodes(:).';
actionDensity = actionDensity(:).';
supportBounds = supportBounds(:).';
N = numel(kNodes);
assert(N >= 3 && numel(actionDensity) == N, ...
    'janssen_fd_action_density_pv:shapeMismatch', ...
    'At least three kNodes and equally sized actionDensity are required.');
assert(numel(supportBounds) == 2 && ...
    all(isfinite(supportBounds)) && supportBounds(2) > supportBounds(1), ...
    'janssen_fd_action_density_pv:support', ...
    'supportBounds must be [lower,upper] with finite increasing values.');
assert(all(isfinite(kNodes) & kNodes > 0) && all(diff(kNodes) > 0) && ...
    all(isfinite(actionDensity) & actionDensity >= 0), ...
    'janssen_fd_action_density_pv:scope', ...
    'kNodes must increase positively and actionDensity must be nonnegative.');
assert(isscalar(g) && isreal(g) && isfinite(g) && g > 0 && ...
    isscalar(h) && isreal(h) && h > 0 && ~isnan(h), ...
    'janssen_fd_action_density_pv:parameters', ...
    'g must be finite positive and h must be positive or Inf.');

lower = supportBounds(1);
upper = supportBounds(2);
dk = (upper - lower) ./ N;
expectedNodes = lower + ((1:N) - 0.5) .* dk;
gridTolerance = 128 .* eps(max(1, max(abs(expectedNodes))));
assert(max(abs(kNodes - expectedNodes)) <= gridTolerance, ...
    'janssen_fd_action_density_pv:cellCenteredGrid', ...
    'kNodes must be uniform cell centres of supportBounds.');
[targetDistance, targetIndex] = min(abs(kNodes - kTarget));
assert(targetDistance <= gridTolerance, ...
    'janssen_fd_action_density_pv:targetNode', ...
    'kTarget must coincide with one cell-centred kNode.');

densitySlope = second_order_slope(actionDensity, dk, targetIndex);
laurent = janssen_finite_depth_action_outer_laurent_1d( ...
    kTarget, g, h);
residueEta = 2 .* laurent.etaResidueOnePlacement;
residuePhiS = 2 .* laurent.phiSResidueOnePlacement;
constantEta = 2 .* laurent.etaFinitePartOnePlacement;
constantPhiS = 2 .* laurent.phiSFinitePartOnePlacement;
densityTarget = actionDensity(targetIndex);

regularizedEta = zeros(1, N);
regularizedPhiS = zeros(1, N);
for nodeIndex = 1:N
    if nodeIndex == targetIndex
        regularizedEta(nodeIndex) = ...
            residueEta .* densitySlope + constantEta .* densityTarget;
        regularizedPhiS(nodeIndex) = ...
            residuePhiS .* densitySlope + constantPhiS .* densityTarget;
        continue;
    end

    delta = kNodes(nodeIndex) - kTarget;
    cross = janssen_finite_depth_action_cross_1d( ...
        kTarget, kNodes(nodeIndex), g, h);
    regularizedEta(nodeIndex) = ...
        2 .* cross.gammaEta .* actionDensity(nodeIndex) ...
        - residueEta .* densityTarget ./ delta;
    regularizedPhiS(nodeIndex) = ...
        2 .* cross.gammaPhiS .* actionDensity(nodeIndex) ...
        - residuePhiS .* densityTarget ./ delta;
end

logarithmicPV = log((upper - kTarget) ./ (kTarget - lower));
etaBracket = dk .* sum(regularizedEta) ...
    + residueEta .* densityTarget .* logarithmicPV;
phiSBracket = dk .* sum(regularizedPhiS) ...
    + residuePhiS .* densityTarget .* logarithmicPV;
assert(all(isfinite([etaBracket, phiSBracket, regularizedEta, ...
    regularizedPhiS])), ...
    'janssen_fd_action_density_pv:nonfinite', ...
    'The singularity-subtracted PV bracket is not finite.');

result.eta = etaBracket;
result.phiS = phiSBracket;
result.kTarget = kTarget;
result.targetIndex = targetIndex;
result.dk = dk;
result.supportBounds = supportBounds;
result.densityTarget = densityTarget;
result.densitySlope = densitySlope;
result.etaResidueTwoPlacements = residueEta;
result.phiSResidueTwoPlacements = residuePhiS;
result.etaFinitePartTwoPlacements = constantEta;
result.phiSFinitePartTwoPlacements = constantPhiS;
result.logarithmicPV = logarithmicPV;
result.regularizedEtaIntegrand = regularizedEta;
result.regularizedPhiSIntegrand = regularizedPhiS;
result.quadrature = ...
    "uniform_cell_center_midpoint_with_analytic_singularity_subtraction";
result.inputSemantics = "continuous_action_density";
result.selfAtomIncluded = false;
result.selfPolicy = "A17_only_for_explicit_Dirac_atoms";
end

function slope = second_order_slope(values, spacing, index)
N = numel(values);
if index == 1
    slope = (-3 .* values(1) + 4 .* values(2) - values(3)) ./ ...
        (2 .* spacing);
elseif index == N
    slope = (3 .* values(N) - 4 .* values(N-1) + values(N-2)) ./ ...
        (2 .* spacing);
else
    slope = (values(index+1) - values(index-1)) ./ ...
        (2 .* spacing);
end
end
