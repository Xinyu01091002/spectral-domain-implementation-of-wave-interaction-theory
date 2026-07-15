function entries = ...
    mf12_to_janssen_target_coordinates_finite_depth_all_distinct_1d( ...
    coeffs, kp)
%MF12_TO_JANSSEN_TARGET_COORDINATES_FINITE_DEPTH_ALL_DISTINCT_1D N=3 gate.
%   For each of the three all-distinct one-conjugate targets, decompose the
%   finite-depth MF12 particular pair at t=0 as
%
%     E_MF12 = E_R + H,
%     P_MF12 = P_R + i*mu_h*H.
%
%   R is Janssen's continuous lambda=0 finite-depth reconstruction.  H is
%   extracted only to verify that the remaining eta/psi pair is one linear
%   target mode; the function does not make H a default or prescribe its
%   evolution.  Scope: exactly three distinct positive 1-D primaries, zero
%   current, finite depth, nonzero targets, and project domain k_p*d>=0.6.

required = {'N', 'g', 'h', 'a', 'b', 'kx', 'ky', 'Ux', 'Uy'};
for fieldIndex = 1:numel(required)
    assert(isfield(coeffs, required{fieldIndex}), ...
        'mf12_janssen_fd_all_distinct:missingField', ...
        'coeffs is missing field %s.', required{fieldIndex});
end
threeToneShape = coeffs.N == 3 && numel(coeffs.kx) == 3 && ...
    numel(coeffs.a) == 3 && numel(coeffs.b) == 3;
assert(threeToneShape, ...
    'mf12_janssen_fd_all_distinct:threeToneOnly', ...
    'The all-distinct coordinate gate requires exactly three primaries.');
depthInScope = isscalar(kp) && isfinite(kp) && kp > 0 && ...
    isfinite(coeffs.h) && coeffs.h > 0 && kp * coeffs.h >= 0.6;
assert(depthInScope, ...
    'mf12_janssen_fd_all_distinct:depthScope', ...
    'The coordinate gate requires finite depth and k_p*d >= 0.6.');

k = coeffs.kx(:).';
positiveDistinct = all(isfinite(k) & k > 0) && ...
    numel(unique(k)) == 3;
oneDimensionalZeroCurrent = all(abs(coeffs.ky(:)) < 1e-12) && ...
    abs(coeffs.Ux) < 1e-12 && abs(coeffs.Uy) < 1e-12;
assert(positiveDistinct && oneDimensionalZeroCurrent, ...
    'mf12_janssen_fd_all_distinct:scope', ...
    ['The coordinate gate requires distinct positive 1-D modes and ', ...
    'zero current.']);

[~, ~, ~, family] = mf12_third_subharmonic_initial_family_1d( ...
    coeffs, 2 .* pi, 8, []);
labels = ["n+1m-1p", "n-1m+1p", "n-1m-1p"];
familyIndex = zeros(1, 3);
for labelIndex = 1:numel(labels)
    matches = find(family.label == labels(labelIndex));
    assert(numel(matches) == 1, ...
        'mf12_janssen_fd_all_distinct:familyCatalogue', ...
        'The N=3 MF12 family must contain one branch labelled %s.', ...
        labels(labelIndex));
    familyIndex(labelIndex) = matches;
end

c = coeffs.a(:).' + 1i .* coeffs.b(:).';
assert(all(abs(c) > 0), ...
    'mf12_janssen_fd_all_distinct:zeroPrimaryAmplitude', ...
    'All primary complex amplitudes must be nonzero for extraction.');
g = coeffs.g;
h = coeffs.h;
omega = @(wavenumber) ...
    janssen_finite_depth_omega_1d(wavenumber, g, h);
f = @(wavenumber) sqrt(omega(wavenumber) ./ (2 .* g));

% Each row is [positive A, positive B, conjugated C, family-label index,
% conjugate stored MF12 branch].  The last MF12 branch is stored at the
% negative of the canonical k_2+k_3-k_1 target and is oriented by
% conjugation, matching the established deep-water convention.
catalogue = [1, 2, 3, 1, 0; 1, 3, 2, 2, 0; 2, 3, 1, 3, 1];
entries = repmat(empty_entry(), 3, 1);
for entryIndex = 1:size(catalogue, 1)
    i = catalogue(entryIndex, 1);
    j = catalogue(entryIndex, 2);
    ell = catalogue(entryIndex, 3);
    labelIndex = catalogue(entryIndex, 4);
    conjugateFamily = logical(catalogue(entryIndex, 5));
    rKernel = janssen_finite_depth_all_distinct_r_1d( ...
        k(i), k(j), k(ell), g, h);
    product = c(i) .* c(j) .* conj(c(ell));
    etaR = rKernel.eta .* product;
    psiR = -1i .* rKernel.phiS .* product;
    etaMap = f(rKernel.target) ./ ...
        (2 .* f(k(i)) .* f(k(j)) .* f(k(ell))) .* product;
    entries(entryIndex) = make_entry([i, j, ell], ...
        familyIndex(labelIndex), rKernel, family, conjugateFamily, ...
        etaR, psiR, etaMap);
end
end

function entry = make_entry(primary, familyIndex, rKernel, family, ...
    conjugateFamily, etaR, psiR, etaMap)
if conjugateFamily
    target = -family.K(familyIndex);
    omegaForced = -family.omega_forced_intrinsic(familyIndex);
    etaMf12 = conj(family.eta_particular(familyIndex));
    psiMf12 = conj(family.psi_particular(familyIndex));
else
    target = family.K(familyIndex);
    omegaForced = family.omega_forced_intrinsic(familyIndex);
    etaMf12 = family.eta_particular(familyIndex);
    psiMf12 = family.psi_particular(familyIndex);
end
targetScale = max(1, abs(rKernel.target));
assert(abs(target-rKernel.target) <= 64 .* eps(targetScale), ...
    'mf12_janssen_fd_all_distinct:targetOrientation', ...
    'The oriented MF12 and Janssen targets do not agree.');

omegaFree = family.omega_free_intrinsic(familyIndex);
deltaMinus = omegaForced - omegaFree;
deltaPlus = omegaForced + omegaFree;
if abs(deltaMinus) <= abs(deltaPlus)
    nearestDelta = deltaMinus;
else
    nearestDelta = deltaPlus;
end
H = etaMf12 - etaR;
psiHomogeneous = 1i .* family.mu_free(familyIndex) .* H;

entry = empty_entry();
entry.kind = "all_distinct";
entry.primary = primary;
entry.target = target;
entry.targetSign = sign(target);
entry.omegaForced = omegaForced;
entry.omegaFree = omegaFree;
entry.deltaMinus = deltaMinus;
entry.deltaPlus = deltaPlus;
entry.nearestDelta = nearestDelta;
entry.beta = family.beta(familyIndex);
entry.etaMF12 = etaMf12;
entry.psiMF12 = psiMf12;
entry.etaR = etaR;
entry.psiR = psiR;
entry.H = H;
entry.psiHomogeneous = psiHomogeneous;
entry.normalCoordinate = H ./ etaMap;
entry.psiResidual = psiMf12 - (psiR + psiHomogeneous);
entry.rKernel = rKernel;
entry.gauge = "janssen_lambda_zero_continuous";
entry.targetCoordinatePolicy = "extracted_MF12_phase_locked_not_default";
end

function entry = empty_entry()
entry = struct( ...
    'kind', "", 'primary', zeros(1, 3), 'target', 0, ...
    'targetSign', 0, 'omegaForced', 0, 'omegaFree', 0, ...
    'deltaMinus', 0, 'deltaPlus', 0, 'nearestDelta', 0, 'beta', 0, ...
    'etaMF12', 0i, 'psiMF12', 0i, 'etaR', 0i, 'psiR', 0i, ...
    'H', 0i, 'psiHomogeneous', 0i, 'normalCoordinate', 0i, ...
    'psiResidual', 0i, 'rKernel', struct(), 'gauge', "", ...
    'targetCoordinatePolicy', "");
end
