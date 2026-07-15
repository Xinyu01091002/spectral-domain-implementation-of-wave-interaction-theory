% Regression for the continuous action-density PV bracket and primary map.

scriptDirectory = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(scriptDirectory);
run(fullfile(matlabDirectory, 'setup_paths.m'));

%% Finite-depth refinement at one exact target node.
g = 1;
h = 1;
kp = 1;
support = [0.5, 1.5];
gridSizes = [41, 81, 161, 321];
eta = zeros(size(gridSizes));
phiS = zeros(size(gridSizes));
for gridIndex = 1:numel(gridSizes)
    N = gridSizes(gridIndex);
    dk = diff(support) ./ N;
    k = support(1) + ((1:N) - 0.5) .* dk;
    density = exp(-((k - 0.92) ./ 0.23).^2) .* ...
        (1 + 0.25 .* (k - 1));
    bracket = janssen_fd_action_density_pv_bracket_1d( ...
        1, density, k, support, g, h);
    eta(gridIndex) = bracket.eta;
    phiS(gridIndex) = bracket.phiS;
    assert(~bracket.selfAtomIncluded && ...
        bracket.inputSemantics == "continuous_action_density", ...
        'janssen_fd_action_density_pv:semantics', ...
        'The PV primitive reported the wrong input/self semantics.');
end
successive = hypot(diff(eta), diff(phiS));
assert(all(diff(successive) < 0) && ...
    successive(end) < successive(1) / 8, ...
    'janssen_fd_action_density_pv:refinement', ...
    'The singularity-subtracted PV bracket did not refine rapidly.');

%% Exact deep-water continuous-bin formula, including the target cell.
N = 9;
support = [0.55, 1.45];
dk = diff(support) ./ N;
k = support(1) + ((1:N) - 0.5) .* dk;
phase = linspace(-0.4, 0.5, N);
density = exp(-((k - 1) ./ 0.22).^2);
c = sqrt(density .* dk) .* exp(1i .* phase);
[aMF12, bMF12, map] = ...
    janssen_fd_action_density_primary_map_1d( ...
    real(c), imag(c), k, support, g, Inf, kp);
omega = sqrt(g .* k);
action = abs(c).^2;
expectedEtaBracket = zeros(1, N);
expectedPhiBracket = zeros(1, N);
for targetIndex = 1:N
    expectedEtaBracket(targetIndex) = ...
        -k(targetIndex).^2 ./ 4 .* sum(action);
    expectedPhiBracket(targetIndex) = ...
        -k(targetIndex) .* omega(targetIndex) ./ 4 .* ...
        sum(action .* (1 + 2 .* omega ./ omega(targetIndex)));
end
deepError = max(abs([map.etaBracket - expectedEtaBracket, ...
    map.phiSBracket - expectedPhiBracket]));
coordinateError = max(abs(aMF12 + 1i .* bMF12 ...
    - c - map.dEtaDiagonal));
assert(deepError < 2e-13 && coordinateError < 2e-15 && ...
    ~map.selfAtomIncluded && map.crossPlacementMultiplicity == 2 && ...
    map.inputSemantics == "continuous_action_density_bins", ...
    'janssen_fd_action_density_pv:deepFormula', ...
    'The continuous-bin deep-water action formula is incorrect.');

%% Global depth gate only: a low-k component remains legal.
support = [0.15, 1.15];
N = 7;
dk = diff(support) ./ N;
k = support(1) + ((1:N) - 0.5) .* dk;
c = 0.01 .* exp(-((k - 0.8) ./ 0.2).^2);
[~, ~, lowMap] = janssen_fd_action_density_primary_map_1d( ...
    c, zeros(size(c)), k, support, 9.81, 0.6, 1);
assert(any(k .* 0.6 < 0.6) && all(isfinite(lowMap.dEtaDiagonal)), ...
    'janssen_fd_action_density_pv:lowComponent', ...
    'A legal low-k component was rejected by a per-component gate.');
rejected = false;
try
    janssen_fd_action_density_primary_map_1d( ...
        c, zeros(size(c)), k, support, 9.81, 0.599, 1);
catch exception
    rejected = strcmp(exception.identifier, ...
        'janssen_fd_action_density_primary:depthScope');
end
assert(rejected, ...
    'janssen_fd_action_density_pv:globalGate', ...
    'The global k_p*h<0.6 case was not rejected.');

fprintf('PV successive norms: %.3e %.3e %.3e; deep error %.3e\n', ...
    successive, deepError);
fprintf(['PASS: continuous action-density PV subtraction refines, matches ', ...
    'the exact deep formula, excludes A17, and uses the global depth gate.\n']);
