function [aMF12, bMF12, map] = janssen_deepwater_primary_coordinate_map_1d(a, b, kx)
%JANSSEN_DEEPWATER_PRIMARY_COORDINATE_MAP_1D Canonical-to-MF12 amplitudes.
%   Maps deep-water, positive-k, unidirectional canonical primary
%   amplitudes r=a+i*b onto the physical first-harmonic labels used by the
%   MF12/Stokes base reconstruction, consistently through cubic order:
%
%     a_MF,i = r_i - k_i^2 r_i |r_i|^2/8
%                    - k_i^2 r_i sum_{j~=i}|r_j|^2/4 + O(r^5).
%
%   The self coefficient is the Janssen single-wave canonical Stokes
%   limit (Appendix A.3, eta/r = (1-(kr)^2/8)cos(theta)+...).  The cross
%   coefficient follows from the one-dimensional continuous-spectrum
%   B^(2)+B^(3) kernel: its factor of two relative to self is required by
%   the different Gaussian self and cross contractions.  This is a
%   primary-coordinate completion, not an added target/free-wave mode.

a = a(:).';
b = b(:).';
kx = kx(:).';
assert(numel(a) == numel(b) && numel(a) == numel(kx), ...
    'janssen_primary_map:shapeMismatch', ...
    'a, b, and kx must have equal lengths.');
assert(all(isfinite(kx) & kx > 0), ...
    'janssen_primary_map:positiveWavenumbersOnly', ...
    'The primary-coordinate map requires finite positive kx.');

r = a + 1i .* b;
action = abs(r).^2;
selfCorrection = -(kx.^2 ./ 8) .* action .* r;
crossAction = sum(action) - action;
crossCorrection = -(kx.^2 ./ 4) .* crossAction .* r;
rMF12 = r + selfCorrection + crossCorrection;

aMF12 = real(rMF12);
bMF12 = imag(rMF12);
map.canonical = r;
map.mf12 = rMF12;
map.self_cubic = selfCorrection;
map.cross_cubic = crossCorrection;
map.order = "r_plus_O_r3";
map.gauge = "janssen_continuous_deepwater_1d";
end
