% Regression for the epsilon-free finite-depth cross-action outer residue.

scriptDirectory = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(scriptDirectory);
run(fullfile(matlabDirectory, 'setup_paths.m'));

g = 1;
p = 1;
h = 0.8;
result = janssen_finite_depth_action_outer_residue_1d(p, g, h);

expectedB2 = 5.255186277013537;
expectedEta = 3.224497576187815;
expectedPhiS = 3.956999455688110;
referenceError = max(abs([result.b2 - expectedB2, ...
    result.etaOnePlacement - expectedEta, ...
    result.phiSOnePlacement - expectedPhiS]));
assert(referenceError < 5e-14, ...
    'janssen_fd_action_outer_residue:reference', ...
    'The analytic outer residue does not match the Wolfram checkpoint.');

omega = janssen_finite_depth_omega_1d(p, g, h);
assert(result.b3 == 0 && result.placementMultiplicity == 2 && ...
    abs(result.phiSOnePlacement ./ result.etaOnePlacement ...
    - g ./ omega) < 5e-15, ...
    'janssen_fd_action_outer_residue:structure', ...
    'The analytic residue does not have the required B2/B3 structure.');

% A small symmetric outer-path sequence is diagnostic only: production
% evaluation above contains no epsilon.  The odd Laurent part must converge
% to the closed residue as the action label coalesces with the target.
epsilon = [1e-3, 5e-4, 2.5e-4];
etaPath = zeros(size(epsilon));
phiSPath = zeros(size(epsilon));
for epsilonIndex = 1:numel(epsilon)
    delta = epsilon(epsilonIndex);
    plus = janssen_finite_depth_action_cross_1d(p, p + delta, g, h);
    minus = janssen_finite_depth_action_cross_1d(p, p - delta, g, h);
    etaPath(epsilonIndex) = ...
        delta .* (plus.gammaEta - minus.gammaEta) ./ 2;
    phiSPath(epsilonIndex) = ...
        delta .* (plus.gammaPhiS - minus.gammaPhiS) ./ 2;
end
etaError = abs(etaPath - result.etaOnePlacement);
phiSError = abs(phiSPath - result.phiSOnePlacement);
assert(all(diff(etaError) < 0) && all(diff(phiSError) < 0) && ...
    etaError(end) < 2e-6 && phiSError(end) < 2e-6, ...
    'janssen_fd_action_outer_residue:path', ...
    'The outer odd-part path does not converge to the analytic residue.');

deep = janssen_finite_depth_action_outer_residue_1d(p, g, Inf);
assert(deep.etaOnePlacement == 0 && deep.phiSOnePlacement == 0 && ...
    deep.b2 == 0 && deep.b3 == 0, ...
    'janssen_fd_action_outer_residue:deepBranch', ...
    'The exact deep-water branch must have zero outer residue.');

fprintf(['PASS: finite-depth outer action residues match the Wolfram ', ...
    'checkpoint, the odd path converges, and h=Inf is exactly zero.\n']);
