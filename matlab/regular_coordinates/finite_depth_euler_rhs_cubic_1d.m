function [etaT, psiT, parts] = ...
    finite_depth_euler_rhs_cubic_1d( ...
    eta, psi, Lx, g, h, uniformCurrent)
%FINITE_DEPTH_EULER_RHS_CUBIC_1D Cubic Zakharov surface equations.
%   Evaluate the finite-depth, one-horizontal-dimensional Euler free-
%   surface right-hand side through cubic order in (eta,psi).  The
%   physical Hamiltonian retains its nonzero cubic contribution; this is
%   not a transformed-Hamiltonian calculation and no triad term is set to
%   zero.
%
%   PSI is the periodic part of the surface potential.  An optional
%   spatially uniform Eulerian current U is represented analytically by
%
%     Phi(x,z,t) = U*x + phiPeriodic(x,z,t).
%
%   The nonperiodic term U*x is never passed through an FFT.  Its exact
%   contribution to the periodic surface equations is instead
%
%     eta_t  -> eta_t  - U*eta_x,
%     psi_t  -> psi_t  - U*psi_x,
%
%   after dropping the spatially constant -U^2/2 Bernoulli gauge.  The
%   default U=0 preserves the original call contract.

if nargin < 6
    uniformCurrent = 0;
end

eta = reshape(eta, 1, []);
psi = reshape(psi, 1, []);
N = numel(eta);
assert(numel(psi) == N && mod(N, 2) == 0 && ...
    all(isfinite([eta, psi])), ...
    'finite_depth_euler_rhs_cubic_1d:field', ...
    'eta and psi must be finite equal-length rows with even length.');
assert(isscalar(Lx) && isfinite(Lx) && Lx > 0 && ...
    isscalar(g) && isfinite(g) && g > 0 && ...
    isscalar(h) && isfinite(h) && h > 0 && ...
    isscalar(uniformCurrent) && isreal(uniformCurrent) && ...
    isfinite(uniformCurrent), ...
    'finite_depth_euler_rhs_cubic_1d:parameters', ...
    ['Lx, g, and finite h must be positive scalars; ', ...
    'uniformCurrent must be a finite real scalar.']);

k = (2 * pi / Lx) .* [0:(N / 2), (-N / 2 + 1):-1];
g0Symbol = abs(k) .* tanh(h .* abs(k));
g0 = @(field) real(ifft(g0Symbol .* fft(field)));
dx = @(field) real(ifft((1i .* k) .* fft(field)));
dxx = @(field) real(ifft((-k .^ 2) .* fft(field)));

g0Psi = g0(psi);
psiX = dx(psi);
etaX = dx(eta);
g1Psi = -g0(eta .* g0Psi) - dx(eta .* psiX);
g2Psi = g0(eta .* g0(eta .* g0Psi)) ...
    + 0.5 .* g0((eta .^ 2) .* dxx(psi)) ...
    + 0.5 .* dxx((eta .^ 2) .* g0Psi);

currentEtaAdvection = -uniformCurrent .* etaX;
currentPsiAdvection = -uniformCurrent .* psiX;
etaT = g0Psi + g1Psi + g2Psi + currentEtaAdvection;
psiT = -g .* eta ...
    - 0.5 .* psiX .^ 2 ...
    + 0.5 .* g0Psi .^ 2 ...
    + g0Psi .* (g1Psi + etaX .* psiX) ...
    + currentPsiAdvection;

parts.g0Psi = g0Psi;
parts.g1Psi = g1Psi;
parts.g2Psi = g2Psi;
parts.etaX = etaX;
parts.psiX = psiX;
parts.uniformCurrent = uniformCurrent;
parts.currentEtaAdvection = currentEtaAdvection;
parts.currentPsiAdvection = currentPsiAdvection;
parts.uniformCurrentRepresentation = ...
    "analytic_Ux_not_periodic_FFT_data";
parts.bernoulliGauge = "spatial_constant_minus_U_squared_over_2_dropped";
parts.order = "Euler_free_surface_through_cubic_plus_uniform_current";
parts.physicalH3Retained = true;
parts.g0Symbol = g0Symbol;
end
