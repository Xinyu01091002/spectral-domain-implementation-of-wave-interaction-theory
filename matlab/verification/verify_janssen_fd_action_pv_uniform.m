% Diagnostic-only uniform-grid PV audit for finite-depth cross action.
%
% This script is not a production spectrum wrapper.  It probes whether the
% distinct-mode Janssen cross-action atom has a numerically convergent
% continuous-spectrum Cauchy principal value on one fixed test density.
% The exact self node q=p is excluded and no A17 self atom is added.
%
% Parameters are g=d=k_p=p=1 and q in [0.6,1.6].  The deliberately
% asymmetric smooth density is
%
%   S(q) = exp(-((q-0.92)/0.26)^2)*(1+0.35*(q-p)).
%
% On the primary grid p is an exact node.  Composite trapezoids are applied
% separately to [qMin,p-dq] and [p+dq,qMax], making the exclusion around p
% explicit and symmetric.  A supplementary cell-midpoint grid places p
% halfway between its two nearest nodes and measures grid sensitivity.

scriptDirectory = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(scriptDirectory);
run(fullfile(matlabDirectory, 'setup_paths.m'));
addpath(genpath(matlabDirectory));

auditTimer = tic;
g = 1;
d = 1;
kp = 1;
p = 1;
qMin = 0.6;
qMax = 1.6;
gridSizes = [51; 101; 201; 401];
assert(kp .* d >= 0.6, ...
    'janssen_fd_action_pv_uniform:projectScope', ...
    'The diagnostic requires k_p*d>=0.6.');

rowCount = numel(gridSizes);
dq = zeros(rowCount, 1);
etaPV = zeros(rowCount, 1);
phiPV = zeros(rowCount, 1);
successiveDifference = zeros(rowCount, 1);
etaHalfGrid = zeros(rowCount, 1);
phiHalfGrid = zeros(rowCount, 1);
halfGridDifference = zeros(rowCount, 1);

% N=26 is one unreported auxiliary predecessor of N=51.  It preserves p
% as a node and makes every reported successiveDifference finite.
predecessorN = 26;
[previousEta, previousPhiS] = node_grid_pv( ...
    predecessorN, qMin, qMax, p, g, d);

for gridIndex = 1:rowCount
    N = gridSizes(gridIndex);
    dq(gridIndex) = (qMax - qMin) ./ (N - 1);
    [etaPV(gridIndex), phiPV(gridIndex)] = node_grid_pv( ...
        N, qMin, qMax, p, g, d);
    [etaHalfGrid(gridIndex), phiHalfGrid(gridIndex)] = ...
        half_grid_pv(N, qMin, qMax, p, g, d);
    successiveDifference(gridIndex) = hypot( ...
        etaPV(gridIndex) - previousEta, ...
        phiPV(gridIndex) - previousPhiS);
    halfGridDifference(gridIndex) = hypot( ...
        etaPV(gridIndex) - etaHalfGrid(gridIndex), ...
        phiPV(gridIndex) - phiHalfGrid(gridIndex));
    previousEta = etaPV(gridIndex);
    previousPhiS = phiPV(gridIndex);
end

allDiagnostics = [dq, etaPV, phiPV, successiveDifference, ...
    etaHalfGrid, phiHalfGrid, halfGridDifference];
assert(all(isfinite(allDiagnostics), 'all'), ...
    'janssen_fd_action_pv_uniform:nonfinite', ...
    'The PV audit produced a nonfinite diagnostic value.');
assert(all(diff(successiveDifference) < 0), ...
    'janssen_fd_action_pv_uniform:noConvergence', ...
    'Successive node-grid differences did not decrease monotonically.');

diagnosticOnly = true(rowCount, 1);
selfIncluded = false(rowCount, 1);
results = table(gridSizes, dq, etaPV, phiPV, ...
    successiveDifference, etaHalfGrid, phiHalfGrid, ...
    halfGridDifference, diagnosticOnly, selfIncluded, ...
    'VariableNames', {'N', 'dk', 'etaPV', 'phiPV', ...
    'successiveDifference', 'etaHalfGrid', 'phiHalfGrid', ...
    'halfGridDifference', 'diagnosticOnly', 'selfIncluded'});
outputPath = fullfile(scriptDirectory, ...
    'janssen_fd_action_pv_uniform.csv');
writetable(results, outputPath);
elapsedSeconds = toc(auditTimer);

disp(results);
fprintf(['DIAGNOSTIC ONLY: uniform-grid finite-depth cross-action PV; ', ...
    'A17 self is not included.\n']);
fprintf('Successive differences:');
fprintf(' %.6e', successiveDifference);
fprintf('\nHalf-grid differences:');
fprintf(' %.6e', halfGridDifference);
fprintf('\nElapsed time: %.3f s\n', elapsedSeconds);
fprintf('Wrote %s\n', outputPath);

function [etaPV, phiPV] = node_grid_pv(N, qMin, qMax, p, g, d)
q = linspace(qMin, qMax, N);
dq = q(2) - q(1);
targetTolerance = 32 * eps(max(abs(q), [], 'all'));
targetIndex = find(abs(q - p) <= targetTolerance);
assert(isscalar(targetIndex), ...
    'janssen_fd_action_pv_uniform:targetNode', ...
    'The primary grid must contain p as one exact node.');
qLeft = q(1:targetIndex-1);
qRight = q(targetIndex+1:end);
assert(~isempty(qLeft) && ~isempty(qRight) && ...
    abs((p - qLeft(end)) - (qRight(1) - p)) <= targetTolerance && ...
    abs(p - qLeft(end) - dq) <= targetTolerance, ...
    'janssen_fd_action_pv_uniform:asymmetricExclusion', ...
    'The node-grid exclusion around p is not symmetric.');
[etaLeft, phiLeft] = cross_integrand(qLeft, p, g, d);
[etaRight, phiRight] = cross_integrand(qRight, p, g, d);
etaPV = trapz(qLeft, etaLeft) + trapz(qRight, etaRight);
phiPV = trapz(qLeft, phiLeft) + trapz(qRight, phiRight);
end

function [etaPV, phiPV] = half_grid_pv(N, qMin, qMax, p, g, d)
dq = (qMax - qMin) / (N - 1);
q = (qMin + dq / 2):dq:(qMax - dq / 2);
separation = sort(abs(q - p));
targetTolerance = 32 * eps(max(abs(q), [], 'all'));
assert(numel(q) == N-1 && separation(1) > 0 && ...
    abs(separation(1) - dq / 2) <= targetTolerance && ...
    abs(separation(2) - dq / 2) <= targetTolerance, ...
    'janssen_fd_action_pv_uniform:halfGrid', ...
    'The sensitivity grid does not place p halfway between nodes.');
[etaIntegrand, phiIntegrand] = cross_integrand(q, p, g, d);
etaPV = dq .* sum(etaIntegrand);
phiPV = dq .* sum(phiIntegrand);
end

function [etaIntegrand, phiIntegrand] = ...
    cross_integrand(q, p, g, d)
etaIntegrand = zeros(size(q));
phiIntegrand = zeros(size(q));
for qIndex = 1:numel(q)
    action = janssen_finite_depth_action_cross_1d( ...
        p, q(qIndex), g, d);
    density = exp(-((q(qIndex)-0.92)./0.26).^2) .* ...
        (1 + 0.35 .* (q(qIndex)-p));
    % Full distinct cross contribution: two ordered placements.  No self.
    etaIntegrand(qIndex) = 2 .* action.gammaEta .* density;
    phiIntegrand(qIndex) = 2 .* action.gammaPhiS .* density;
end
end
