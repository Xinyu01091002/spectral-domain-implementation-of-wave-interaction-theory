function entries = ...
    mf12_to_janssen_target_coordinates_finite_depth_repeated_1d( ...
    coeffs, kp)
%MF12_TO_JANSSEN_TARGET_COORDINATES_FINITE_DEPTH_REPEATED_1D Two-tone map.
%   Decomposes each signed finite-depth MF12 repeated-target particular at
%   t=0 into the continuous lambda=0 Janssen reconstruction R_h and one
%   homogeneous linear target wave:
%
%     E_MF12 = E_R + H,
%     P_MF12 = P_R + i*mu_h*H.
%
%   The function returns the physical elevation coordinate H and the
%   corresponding normal-coordinate coefficient. It does not set H, use a
%   phase-locked small-divisor quotient, or define a time evolution law.
%   Scope: two distinct positive 1-D primaries, finite depth, zero current,
%   and project domain k_p*d >= 0.6.

required = {'N', 'g', 'h', 'a', 'b', 'kx', 'ky', 'Ux', 'Uy'};
for fieldIndex = 1:numel(required)
    assert(isfield(coeffs, required{fieldIndex}), ...
        'mf12_janssen_fd_repeated:missingField', ...
        'coeffs is missing field %s.', required{fieldIndex});
end
hasTwoPrimaries = coeffs.N == 2 && numel(coeffs.kx) == 2 && ...
    numel(coeffs.a) == 2 && numel(coeffs.b) == 2;
assert(hasTwoPrimaries, ...
    'mf12_janssen_fd_repeated:twoToneOnly', ...
    'This first finite-depth coordinate gate requires exactly two primaries.');
assert(isscalar(kp) && isfinite(kp) && kp > 0 && ...
    isfinite(coeffs.h) && coeffs.h > 0 && kp * coeffs.h >= 0.6, ...
    'mf12_janssen_fd_repeated:depthScope', ...
    'The coordinate gate requires finite depth and k_p*d >= 0.6.');
k = coeffs.kx(:).';
assert(all(isfinite(k) & k > 0) && k(1) ~= k(2) && ...
    all(abs(coeffs.ky(:)) < 1e-12) && ...
    abs(coeffs.Ux) < 1e-12 && abs(coeffs.Uy) < 1e-12, ...
    'mf12_janssen_fd_repeated:scope', ...
    'The coordinate gate requires distinct positive 1-D modes and zero current.');

[~, ~, ~, family] = mf12_third_subharmonic_initial_family_1d( ...
    coeffs, 2 .* pi, 8, []);
assert(numel(family.K) == 2 && ...
    all(family.label == ["n-2m"; "2n-m"]), ...
    'mf12_janssen_fd_repeated:familyCatalogue', ...
    'The two-tone MF12 family does not contain the expected repeated targets.');

c = coeffs.a(:).' + 1i .* coeffs.b(:).';
assert(all(abs(c) > 0), ...
    'mf12_janssen_fd_repeated:zeroPrimaryAmplitude', ...
    'Both primary complex amplitudes must be nonzero for coordinate extraction.');
g = coeffs.g;
h = coeffs.h;
omega = @(wavenumber) ...
    janssen_finite_depth_omega_1d(wavenumber, g, h);
f = @(wavenumber) sqrt(omega(wavenumber) ./ (2 .* g));

entries = repmat(empty_entry(), 2, 1);

% MF12 row 2 is the direct target K=2*k_1-k_2.
r12 = janssen_finite_depth_repeated_r_1d(k(1), k(2), g, h);
product12 = c(1).^2 .* conj(c(2));
etaR12 = r12.eta .* product12;
psiR12 = -1i .* r12.phiS .* product12;
etaMap12 = f(r12.target) ./ (4 .* f(k(1)).^2 .* f(k(2))) .* ...
    product12;
entries(1) = make_entry([1, 1, 2], 2, r12, family, ...
    false, etaR12, psiR12, etaMap12);

% MF12 row 1 stores K=k_1-2*k_2. Conjugate that coefficient so this entry
% uses the canonical ordered target K=2*k_2-k_1, matching the deep-water
% coordinate-map convention.
r21 = janssen_finite_depth_repeated_r_1d(k(2), k(1), g, h);
product21 = c(2).^2 .* conj(c(1));
etaR21 = r21.eta .* product21;
psiR21 = -1i .* r21.phiS .* product21;
etaMap21 = f(r21.target) ./ ...
    (4 .* f(k(2)).^2 .* f(k(1))) .* product21;
entries(2) = make_entry([2, 2, 1], 1, r21, family, ...
    true, etaR21, psiR21, etaMap21);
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
assert(abs(target - rKernel.target) < 1e-12, ...
    'mf12_janssen_fd_repeated:targetOrientation', ...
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
entry.kind = "repeated";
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
