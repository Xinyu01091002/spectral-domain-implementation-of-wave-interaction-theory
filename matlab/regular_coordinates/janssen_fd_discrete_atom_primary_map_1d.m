function [aMF12, bMF12, map] = ...
    janssen_fd_discrete_atom_primary_map_1d(a, b, kx, g, h, kp)
%JANSSEN_FD_DISCRETE_ATOM_PRIMARY_MAP_1D Finite-depth primary map.
%   Map distinct positive unidirectional canonical atoms c=a+i*b to the
%   physical first-harmonic elevation labels through cubic order.  For
%   target atom p,
%
%     dEta_p = c_p * (GammaEtaSelf(p)*|c_p|^2
%       + 2*sum_{q~=p} GammaEtaOne(p,q)*|c_q|^2).
%
%   The self term is the unique A13--A17 ordered tuple.  Every distinct
%   cross action has two ordered placements, hence the explicit factor 2.
%   The matching Janssen surface-potential cubic coefficient PhiS_p is
%   retained in map.phiSCubic; its Fourier coefficient is -1i*PhiS_p.
%
%   This function is only for true discrete atoms.  Bins representing a
%   continuous action density require a separate principal-value map and
%   must not use this atomic self rule.  The catalogue-level project gate
%   is global k_p*h>=0.6; individual components may have k*h<0.6.

a = a(:).';
b = b(:).';
kx = kx(:).';
N = numel(a);
shapeIsValid = N >= 1 && numel(b) == N && numel(kx) == N;
assert(shapeIsValid, ...
    'janssen_fd_discrete_atom_primary:shapeMismatch', ...
    'a, b, and kx must have equal nonzero lengths.');
assert(isreal(a) && isreal(b) && ...
    all(isfinite(a)) && all(isfinite(b)), ...
    'janssen_fd_discrete_atom_primary:amplitude', ...
    'a and b must contain finite real canonical amplitudes.');
positiveDistinct = all(isfinite(kx) & kx > 0) && ...
    numel(unique(kx)) == N;
assert(positiveDistinct, ...
    'janssen_fd_discrete_atom_primary:scope', ...
    'kx must contain distinct finite positive unidirectional modes.');
assert(isscalar(g) && isreal(g) && isfinite(g) && g > 0, ...
    'janssen_fd_discrete_atom_primary:gravity', ...
    'g must be a finite positive scalar.');
validDepth = isscalar(h) && isreal(h) && h > 0 && ~isnan(h);
validPeak = isscalar(kp) && isreal(kp) && isfinite(kp) && kp > 0;
assert(validDepth && validPeak && kp * h >= 0.6, ...
    'janssen_fd_discrete_atom_primary:depthScope', ...
    'The global primary-map gate requires h>0 and k_p*h >= 0.6.');

c = a + 1i .* b;
actionDensityAtoms = abs(c).^2;
etaSelfCubic = complex(zeros(1, N));
etaCrossCubic = complex(zeros(1, N));
phiSSelfCubic = complex(zeros(1, N));
phiSCrossCubic = complex(zeros(1, N));

for targetIndex = 1:N
    self = janssen_finite_depth_single_wave_action_1d( ...
        kx(targetIndex), g, h);
    etaSelfCubic(targetIndex) = c(targetIndex) .* ...
        self.etaSelf .* actionDensityAtoms(targetIndex);
    phiSSelfCubic(targetIndex) = c(targetIndex) .* ...
        self.phiSSelf .* actionDensityAtoms(targetIndex);

    for actionIndex = 1:N
        if actionIndex == targetIndex
            continue;
        end
        cross = janssen_finite_depth_action_cross_1d( ...
            kx(targetIndex), kx(actionIndex), g, h);
        amplitude = c(targetIndex) .* ...
            actionDensityAtoms(actionIndex);
        etaCrossCubic(targetIndex) = etaCrossCubic(targetIndex) + ...
            2 .* cross.gammaEta .* amplitude;
        phiSCrossCubic(targetIndex) = ...
            phiSCrossCubic(targetIndex) + ...
            2 .* cross.gammaPhiS .* amplitude;
    end
end

dEtaDiagonal = etaSelfCubic + etaCrossCubic;
phiSCubic = phiSSelfCubic + phiSCrossCubic;
cMF12 = c + dEtaDiagonal;
aMF12 = real(cMF12);
bMF12 = imag(cMF12);

map.canonical = c;
map.mf12 = cMF12;
map.actionAtoms = actionDensityAtoms;
map.dEtaDiagonal = dEtaDiagonal;
map.etaSelfCubic = etaSelfCubic;
map.etaCrossCubic = etaCrossCubic;
map.phiSCubic = phiSCubic;
map.phiSSelfCubic = phiSSelfCubic;
map.phiSCrossCubic = phiSCrossCubic;
map.phiCoefficient = -1i .* phiSCubic;
map.kx = kx;
map.g = g;
map.depth = h;
map.kp = kp;
map.order = "c_plus_O_c3";
map.gauge = "janssen_finite_depth_discrete_atom_action";
map.inputSemantics = "discrete_atoms";
map.continuousDensityPolicy = "not_supported_requires_pv";
map.selfPlacementMultiplicity = 1;
map.crossPlacementMultiplicity = 2;
map.depthGatePolicy = "global_kp_times_h_at_least_0p6";
end
