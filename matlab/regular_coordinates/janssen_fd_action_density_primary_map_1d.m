function [aMF12, bMF12, map] = ...
    janssen_fd_action_density_primary_map_1d( ...
    a, b, kx, supportBounds, g, h, kp)
%JANSSEN_FD_ACTION_DENSITY_PRIMARY_MAP_1D Continuous-spectrum PV map.
%   Map uniform cell-centred canonical spectrum bins c=a+i*b onto MF12
%   physical first-harmonic labels through the finite-depth Janssen
%   continuous action-density diagonal transform.  The input normalization
%   is |c_j|^2=S(k_j)*dk.  Each target uses the analytic singularity-
%   subtracted two-placement principal-value bracket; no A17 atom is added.
%
%   Scope is positive unidirectional bins and global k_p*h>=0.6.  Individual
%   bins may have k*h<0.6.  Explicit Dirac atoms must instead use
%   janssen_fd_discrete_atom_primary_map_1d.

a = a(:).';
b = b(:).';
kx = kx(:).';
N = numel(a);
assert(N >= 3 && numel(b) == N && numel(kx) == N, ...
    'janssen_fd_action_density_primary:shapeMismatch', ...
    'a, b, and kx must have equal length of at least three.');
assert(isreal(a) && isreal(b) && all(isfinite(a)) && all(isfinite(b)), ...
    'janssen_fd_action_density_primary:amplitude', ...
    'a and b must contain finite real canonical amplitudes.');
assert(isscalar(kp) && isreal(kp) && isfinite(kp) && kp > 0 && ...
    isscalar(h) && isreal(h) && h > 0 && ~isnan(h) && kp * h >= 0.6, ...
    'janssen_fd_action_density_primary:depthScope', ...
    'The global primary-map gate requires h>0 and k_p*h>=0.6.');

supportBounds = supportBounds(:).';
assert(numel(supportBounds) == 2 && supportBounds(2) > supportBounds(1), ...
    'janssen_fd_action_density_primary:support', ...
    'supportBounds must be an increasing two-element vector.');
dk = (supportBounds(2) - supportBounds(1)) ./ N;
c = a + 1i .* b;
actionDensity = abs(c).^2 ./ dk;
etaBracket = zeros(1, N);
phiSBracket = zeros(1, N);
residueEta = zeros(1, N);
residuePhiS = zeros(1, N);

for targetIndex = 1:N
    bracket = janssen_fd_action_density_pv_bracket_1d( ...
        kx(targetIndex), actionDensity, kx, supportBounds, g, h);
    etaBracket(targetIndex) = bracket.eta;
    phiSBracket(targetIndex) = bracket.phiS;
    residueEta(targetIndex) = bracket.etaResidueTwoPlacements;
    residuePhiS(targetIndex) = bracket.phiSResidueTwoPlacements;
end

dEtaDiagonal = c .* etaBracket;
phiSCubic = c .* phiSBracket;
cMF12 = c + dEtaDiagonal;
aMF12 = real(cMF12);
bMF12 = imag(cMF12);

map.canonical = c;
map.mf12 = cMF12;
map.actionDensity = actionDensity;
map.dk = dk;
map.supportBounds = supportBounds;
map.dEtaDiagonal = dEtaDiagonal;
map.phiSCubic = phiSCubic;
map.phiCoefficient = -1i .* phiSCubic;
map.etaBracket = etaBracket;
map.phiSBracket = phiSBracket;
map.etaResidueTwoPlacements = residueEta;
map.phiSResidueTwoPlacements = residuePhiS;
map.kx = kx;
map.g = g;
map.depth = h;
map.kp = kp;
map.order = "c_plus_O_c3";
map.gauge = "janssen_finite_depth_continuous_action_density_pv";
map.inputSemantics = "continuous_action_density_bins";
map.normalization = "abs_c_squared_equals_S_times_dk";
map.selfAtomIncluded = false;
map.selfPolicy = "A17_only_for_explicit_Dirac_atoms";
map.crossPlacementMultiplicity = 2;
map.depthGatePolicy = "global_kp_times_h_at_least_0p6";
map.quadrature = ...
    "uniform_cell_center_midpoint_with_analytic_singularity_subtraction";
end
