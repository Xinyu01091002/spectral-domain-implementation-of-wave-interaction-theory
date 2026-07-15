function [eta, phiS, X, Y, parts] = ...
    mf12_canonical_t0_surface_fd_atoms_1d( ...
    coeffs, kp, Lx, Ly, Nx, Ny)
%MF12_CANONICAL_T0_SURFACE_FD_ATOMS_1D Finite-depth atomic zero-section.
%   Reconstruct the finite-depth, positive-k, unidirectional MF12 surface
%   at t=0 after replacing the singular non-diagonal third-difference
%   particular solution by the epsilon-free Janssen lambda=0 canonical
%   coordinate.  The input primaries are true discrete canonical atoms.
%
%   The finite-depth Janssen diagonal action is incorporated in two parts:
%   its elevation coefficient maps canonical primaries to the physical
%   first-harmonic labels consumed by MF12, and its independent surface-
%   potential coefficient replaces MF12's native cubic carrier projection.
%   The remaining off-diagonal ordered one-conjugate sector is then added
%   once.  Consequently no diagonal term is double counted.
%
%   The target coordinate is H_K=0 by default.  Optional target_free data
%   are passed to the MF12 spectral surface as an independent O(c^3)
%   coordinate and are added exactly once.  K=0 remains an excluded
%   mass/set-down/potential-gauge mode.
%
%   Scope: finite h, t=0, zero current, distinct positive primary atoms,
%   and the global project gate k_p*h>=0.6.  Individual components may
%   have k*h<0.6.  Continuous-density bins require a separate PV map and
%   must not use this discrete-atom wrapper.

required = {'g', 'h', 'a', 'b', 'kx', 'ky', 'Ux', 'Uy'};
for fieldIndex = 1:numel(required)
    assert(isfield(coeffs, required{fieldIndex}), ...
        'mf12_canonical_t0_fd_atoms:missingField', ...
        'coeffs is missing field %s.', required{fieldIndex});
end

kx = coeffs.kx(:);
ky = coeffs.ky(:);
N = numel(kx);
assert(N >= 1 && numel(coeffs.a) == N && numel(coeffs.b) == N && ...
    numel(ky) == N, ...
    'mf12_canonical_t0_fd_atoms:shapeMismatch', ...
    'Primary amplitudes and wavenumbers must have equal size.');
assert(all(isfinite([coeffs.a(:); coeffs.b(:)])), ...
    'mf12_canonical_t0_fd_atoms:nonfinitePrimary', ...
    'Primary amplitudes must be finite.');
assert(Ny == 1 && all(abs(ky) < 1e-12), ...
    'mf12_canonical_t0_fd_atoms:unidirectionalOnly', ...
    'The finite-depth atomic wrapper requires Ny=1 and ky=0.');
assert(all(isfinite(kx) & kx > 0) && numel(unique(kx)) == N, ...
    'mf12_canonical_t0_fd_atoms:positiveDistinctOnly', ...
    'Primary kx must be distinct finite positive wavenumbers.');
assert(isscalar(coeffs.Ux) && isscalar(coeffs.Uy) && ...
    all(isfinite([coeffs.Ux, coeffs.Uy])) && ...
    abs(coeffs.Ux) < 1e-12 && abs(coeffs.Uy) < 1e-12, ...
    'mf12_canonical_t0_fd_atoms:zeroCurrentOnly', ...
    'The finite-depth atomic wrapper requires Ux=Uy=0.');
assert(isscalar(coeffs.h) && isreal(coeffs.h) && ...
    isfinite(coeffs.h) && coeffs.h > 0 && ...
    isscalar(kp) && isreal(kp) && isfinite(kp) && kp > 0 && ...
    kp * coeffs.h >= 0.6, ...
    'mf12_canonical_t0_fd_atoms:depthScope', ...
    'The global wrapper gate requires finite h>0 and k_p*h>=0.6.');
assert(isscalar(Lx) && isfinite(Lx) && Lx > 0 && ...
    isscalar(Ly) && isfinite(Ly) && Ly > 0 && ...
    isscalar(Nx) && isfinite(Nx) && Nx == round(Nx) && Nx >= 1, ...
    'mf12_canonical_t0_fd_atoms:grid', ...
    'Lx, Ly, and Nx must define a finite positive grid.');
hasTargetFree = isfield(coeffs, 'target_free') && ...
    ~isempty(coeffs.target_free);
if hasTargetFree
    validate_target_free_1d(coeffs.target_free);
end

% Map only the physical primary label.  R_h below continues to consume the
% original canonical atoms: inserting the O(c^3) map into a cubic product
% would change it only at O(c^5).
[aMF12, bMF12, primaryMap] = ...
    janssen_fd_discrete_atom_primary_map_1d( ...
    coeffs.a, coeffs.b, kx, coeffs.g, coeffs.h, kp);
baseCoeffs = mf12_spectral_coefficients(3, coeffs.g, coeffs.h, ...
    aMF12, bMF12, coeffs.kx, coeffs.ky, coeffs.Ux, coeffs.Uy, ...
    struct('enable_subharmonic', false));
assert(isfield(baseCoeffs, 'superharmonic_only') && ...
    baseCoeffs.superharmonic_only, ...
    'mf12_canonical_t0_fd_atoms:phaseLockedBuild', ...
    'The base builder must omit phase-locked third-difference arrays.');
assert_all_numeric_fields_finite(baseCoeffs);

% target_free is an independent O(c^3) coordinate.  Passing it only here
% prevents it from entering either the lower-order coefficient builder or
% the Janssen off-diagonal catalogue.
targetFreeCount = 0;
if hasTargetFree
    baseCoeffs.target_free = coeffs.target_free;
    if isfield(coeffs.target_free, 'kx')
        targetFreeCount = numel(coeffs.target_free.kx);
    end
end
[etaBase, phiBase, X, Y] = mf12_spectral_surface( ...
    baseCoeffs, Lx, Ly, Nx, Ny, 0);

% Replace the native MF12 carrier projection exactly at the complex FFT-
% coefficient level.  Relative to the canonical linear carrier, the
% native cubic coefficient is
%
%   i*mu*(cMF12-cCanonical) + i*muStar(base)*cMF12,
%
% while Janssen requires -i*PhiSCubic.  This exact subtraction avoids an
% unnecessary O(c^5) residue at finite test amplitudes.
cCanonical = coeffs.a(:).' + 1i .* coeffs.b(:).';
cMF12 = aMF12(:).' + 1i .* bMF12(:).';
muBase = baseCoeffs.mu(:).';
muStarBase = baseCoeffs.muStar(:).';
nativeCubicPhiCoefficient = 1i .* muBase .* ...
    (cMF12 - cCanonical) + 1i .* muStarBase .* cMF12;
janssenCubicPhiCoefficient = -1i .* primaryMap.phiSCubic;
phiMF12Diagonal = carrier_complex_field( ...
    kx, nativeCubicPhiCoefficient, Lx, Nx);
phiJanssenDiagonal = carrier_complex_field( ...
    kx, janssenCubicPhiCoefficient, Lx, Nx);
phiDiagonalCompletion = phiJanssenDiagonal - phiMF12Diagonal;
phiBase = phiBase + phiDiagonalCompletion;

[etaOffdiagonal, phiOffdiagonal, xOffdiagonal, catalogue] = ...
    janssen_finite_depth_ordered_offdiagonal_spectral_1d( ...
    coeffs, kp, Lx, Nx);
assert(all(isfinite([catalogue.kx; catalogue.etaCoefficient; ...
    catalogue.phiCoefficient])), ...
    'mf12_canonical_t0_fd_atoms:nonfiniteCatalogue', ...
    'The finite-depth Janssen off-diagonal catalogue is not finite.');
assert(max(abs(X(1, :) - xOffdiagonal)) < 1e-12, ...
    'mf12_canonical_t0_fd_atoms:gridMismatch', ...
    'The MF12 and finite-depth Janssen grids do not agree.');

etaOffdiagonal = reshape(etaOffdiagonal, 1, []);
phiOffdiagonal = reshape(phiOffdiagonal, 1, []);
eta = etaBase + etaOffdiagonal;
phiS = phiBase + phiOffdiagonal;

parts.eta_mf12_without_third_difference = etaBase;
parts.phi_mf12_without_third_difference = phiBase;
parts.eta_regular_third_difference = etaOffdiagonal;
parts.phi_regular_third_difference = phiOffdiagonal;
parts.phi_mf12_diagonal_replaced = phiMF12Diagonal;
parts.phi_janssen_diagonal = phiJanssenDiagonal;
parts.phi_diagonal_completion = phiDiagonalCompletion;
parts.catalogue = catalogue;
parts.primary_coordinate_map = primaryMap;
parts.target_free_count = targetFreeCount;
parts.target_coordinate_convention = "canonical_zero_section";
parts.target_free_owner = "mf12_base_independent_linear_coordinate";
parts.inputSemantics = "discrete_atoms";
parts.continuousDensityPolicy = "not_supported_requires_pv";
parts.mf12_base_primary_label = ...
    "janssen_finite_depth_discrete_atom_to_mf12_physical_O_c3";
parts.phase_locked_coordinate_consumed_by_wrapper = false;
parts.zero_wavenumber_target_policy = ...
    "excluded_mass_and_potential_gauge_mode";
parts.depthGatePolicy = "global_kp_times_h_at_least_0p6";
parts.mf12BaseBuilder = ...
    "mf12_spectral_coefficients_enable_subharmonic_false";
parts.phase_locked_coefficients_precomputed_by_wrapper = false;
parts.input_precomputed_coefficients_ignored = true;
parts.kp = kp;
end

function phi = carrier_complex_field(k, coefficient, Lx, Nx)
dk = 2 .* pi ./ Lx;
u = k(:) ./ dk;
coefficient = coefficient(:);
base = floor(u);
fraction = u - base;
tolerance = 1e-12;
fraction(abs(fraction) < tolerance) = 0;
fraction(abs(fraction - 1) < tolerance) = 1;
indices = [mod(base, Nx) + 1; mod(base + 1, Nx) + 1];
weights = [1 - fraction; fraction];
spectrum = accumarray(indices, [ ...
    coefficient .* weights(1:numel(coefficient)); ...
    coefficient .* weights(numel(coefficient)+1:end)], ...
    [Nx, 1], @sum, 0);
phi = real(ifft(spectrum)).' .* Nx;
end

function validate_target_free_1d(targetFree)
required = {'kx', 'ky', 'hC', 'hS'};
for fieldIndex = 1:numel(required)
    assert(isfield(targetFree, required{fieldIndex}), ...
        'mf12_canonical_t0_fd_atoms:targetFreeMissingField', ...
        'target_free is missing field %s.', required{fieldIndex});
end
kx = targetFree.kx(:);
ky = targetFree.ky(:);
hC = targetFree.hC(:);
hS = targetFree.hS(:);
count = numel(kx);
assert(count >= 1 && numel(ky) == count && numel(hC) == count && ...
    numel(hS) == count && all(isfinite([kx; ky; hC; hS])) && ...
    all(abs(kx) > 0) && all(abs(ky) < 1e-12), ...
    'mf12_canonical_t0_fd_atoms:targetFreeScope', ...
    'target_free must contain finite nonzero kx, ky=0, and equal sizes.');
end

function assert_all_numeric_fields_finite(coefficients)
names = fieldnames(coefficients);
for nameIndex = 1:numel(names)
    value = coefficients.(names{nameIndex});
    if isnumeric(value)
        assert(all(isfinite(value), 'all'), ...
            'mf12_canonical_t0_fd_atoms:nonfiniteBaseCoefficient', ...
            'MF12 base coefficient field %s contains Inf or NaN.', ...
            names{nameIndex});
    end
end
end
