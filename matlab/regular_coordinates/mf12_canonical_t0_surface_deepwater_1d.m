function [eta, phiS, X, Y, parts] = mf12_canonical_t0_surface_deepwater_1d( ...
    coeffs, Lx, Ly, Nx, Ny)
%MF12_CANONICAL_T0_SURFACE_DEEPWATER_1D Finite canonical MF12 surface at t=0.
%   Reconstructs the complete MF12 surface except that the non-diagonal
%   third-order difference-frequency sector is represented by the regular
%   Janssen/Krasitskii canonical map R instead of the phase-locked MF12
%   particular solution.  No -T/detuning coordinate is evaluated.  Before
%   evaluating the MF12 base, its physical first-harmonic labels are
%   obtained from the canonical primaries by the deterministic Janssen
%   diagonal/action map through cubic order.  The cubic carrier-potential
%   projection is also completed with that continuous diagonal action:
%   this replaces only MF12's native muStar carrier projection, which can
%   differ from the deep-water limit for broad carrier pairs.
%
%   The default target canonical coordinate is the zero-section: the input
%   free spectrum contains only coeffs.a/coeffs.b.  An optional
%   coeffs.target_free collection is added exactly once as an independent
%   target coordinate.  Its convention is the same as
%   janssen_deepwater_regular_subharmonic_spectral_1d.
%
%   This first interface is deliberately restricted to deep-water,
%   positive-kx, one-dimensional, zero-current inputs and to t=0.
%   It does not consume phase-locked third-difference coefficients.  The
%   legacy coefficient builder may nevertheless have precomputed those
%   unused arrays before this wrapper is called.

required = {'g', 'h', 'a', 'b', 'kx', 'ky', 'Ux', 'Uy', 'mu', 'muStar'};
for q = 1:numel(required)
    assert(isfield(coeffs, required{q}), ...
        'mf12_canonical_t0:missingField', ...
        'coeffs is missing field %s.', required{q});
end

kx = coeffs.kx(:);
ky = coeffs.ky(:);
assert(Ny == 1 && all(abs(ky) < 1e-12), ...
    'mf12_canonical_t0:unidirectionalOnly', ...
    'canonical_t0 currently requires Ny=1 and ky=0.');
assert(all(isfinite(kx) & kx > 0), ...
    'mf12_canonical_t0:positiveWavenumbersOnly', ...
    'canonical_t0 currently requires finite positive primary kx.');
assert(abs(coeffs.Ux) < 1e-12 && abs(coeffs.Uy) < 1e-12, ...
    'mf12_canonical_t0:zeroCurrentOnly', ...
    'canonical_t0 currently requires Ux=Uy=0.');
deepness = coeffs.h .* min(kx);
assert(deepness >= 20, ...
    'mf12_canonical_t0:deepWaterOnly', ...
    'canonical_t0 requires min(kx)*h >= 20 (or h=Inf).');

% MF12 uses physical first-harmonic labels, whereas the input primaries to
% this canonical interface are Janssen free-wave coordinates.  Rebuild the
% MF12 coefficient table at the mapped labels.  The regular R sector below
% deliberately retains the original canonical primaries: changing its
% cubic product by this O(r^3) map would only affect O(r^5).
[aMF12, bMF12, primaryMap] = ...
    janssen_deepwater_primary_coordinate_map_1d(coeffs.a, coeffs.b, kx);
baseCoeffs = mf12_direct_coefficients(3, coeffs.g, coeffs.h, aMF12, bMF12, ...
    coeffs.kx, coeffs.ky, coeffs.Ux, coeffs.Uy);

% The ordinary MF12 surface supplies every sector except the singular
% non-diagonal third-order differences.  Remove target_free here because
% the regular-coordinate call below is the sole owner of that coordinate.
baseCoeffs.third_order_subharmonic_mode = 'skip';
[etaBase, phiBase, X, Y] = mf12_spectral_surface( ...
    baseCoeffs, Lx, Ly, Nx, Ny, 0);

% The mapped MF12 carrier potential has the cubic projection
% dPhi_MF = -[mu(c_MF-c)+muStar(c)c], deposited as -i*dPhi_MF.
% Replace only that projection by the independent continuous Janssen
% diagonal action.  This is a deterministic coordinate completion, not a
% target/free-wave addition; all non-carrier MF12 sectors stay unchanged.
cCanonical = coeffs.a(:).' + 1i .* coeffs.b(:).';
cMF12 = aMF12(:).' + 1i .* bMF12(:).';
mu = coeffs.mu(:).';
muStar = coeffs.muStar(:).';
dPhiMF12 = -(mu .* (cMF12 - cCanonical) + muStar .* cCanonical);
phiMF12Diagonal = diagonal_potential_field(kx, dPhiMF12, Lx, Nx);
[~, phiJanssenDiagonal] = janssen_deepwater_diagonal_action_spectral_1d( ...
    coeffs, Lx, Nx);
phiDiagonalCompletion = reshape(phiJanssenDiagonal, 1, []) - phiMF12Diagonal;
phiBase = phiBase + phiDiagonalCompletion;

[etaRegular, phiRegular, xRegular, catalogue] = ...
    janssen_deepwater_regular_subharmonic_spectral_1d(coeffs, Lx, Nx, 0);
assert(max(abs(X(1, :) - xRegular)) < 1e-12, ...
    'mf12_canonical_t0:gridMismatch', ...
    'The MF12 and regular-coordinate spatial grids do not agree.');

etaRegular = reshape(etaRegular, 1, []);
phiRegular = reshape(phiRegular, 1, []);
eta = etaBase + etaRegular;
phiS = phiBase + phiRegular;

parts.eta_mf12_without_third_difference = etaBase;
parts.phi_mf12_without_third_difference = phiBase;
parts.eta_regular_third_difference = etaRegular;
parts.phi_regular_third_difference = phiRegular;
parts.phi_mf12_diagonal_replaced = phiMF12Diagonal;
parts.phi_janssen_diagonal = reshape(phiJanssenDiagonal, 1, []);
parts.phi_diagonal_completion = phiDiagonalCompletion;
parts.catalogue = catalogue;
parts.target_coordinate_convention = "canonical_zero_section";
parts.primary_coordinate_map = primaryMap;
parts.mf12_base_primary_label = "janssen_canonical_to_mf12_physical_O_r3";
parts.target_free_count = sum(catalogue.kind == "target_free");
parts.phase_locked_coordinate_consumed_by_wrapper = false;
parts.zero_wavenumber_target_policy = ...
    "excluded_mass_and_potential_gauge_mode";
end

function phi = diagonal_potential_field(k, dPhi, Lx, Nx)
dk = 2 * pi / Lx;
u = k(:) ./ dk;
dPhi = dPhi(:);
base = floor(u);
fraction = u - base;
tol = 1e-12;
fraction(abs(fraction) < tol) = 0;
fraction(abs(fraction - 1) < tol) = 1;
indices = [mod(base, Nx) + 1; mod(base + 1, Nx) + 1];
weights = [1 - fraction; fraction];
values = -1i .* dPhi;
spectrum = accumarray(indices, [values .* weights(1:numel(values)); ...
    values .* weights(numel(values)+1:end)], [Nx, 1], @sum, 0);
phi = real(ifft(spectrum)).' .* Nx;
end
