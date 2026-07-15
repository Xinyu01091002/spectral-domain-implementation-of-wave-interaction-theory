function [etaT, psiT, parts] = ...
    finite_depth_euler_rhs_cubic_1d(eta, psi, Lx, g, h)
%FINITE_DEPTH_EULER_RHS_CUBIC_1D Cubic Zakharov surface equations.
%   Evaluate the finite-depth, one-horizontal-dimensional Euler free-
%   surface right-hand side through cubic order in (eta,psi).  The
%   physical Hamiltonian retains its nonzero cubic contribution; this is
%   not a transformed-Hamiltonian calculation and no triad term is set to
%   zero.

eta = reshape(eta, 1, []);
psi = reshape(psi, 1, []);
N = numel(eta);
assert(numel(psi) == N && mod(N, 2) == 0 && ...
    all(isfinite([eta, psi])), ...
    'finite_depth_euler_rhs_cubic_1d:field', ...
    'eta and psi must be finite equal-length rows with even length.');
assert(isscalar(Lx) && isfinite(Lx) && Lx > 0 && ...
    isscalar(g) && isfinite(g) && g > 0 && ...
    isscalar(h) && isfinite(h) && h > 0, ...
    'finite_depth_euler_rhs_cubic_1d:parameters', ...
    'Lx, g, and finite h must be positive scalars.');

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

etaT = g0Psi + g1Psi + g2Psi;
psiT = -g .* eta ...
    - 0.5 .* psiX .^ 2 ...
    + 0.5 .* g0Psi .^ 2 ...
    + g0Psi .* (g1Psi + etaX .* psiX);

parts.g0Psi = g0Psi;
parts.g1Psi = g1Psi;
parts.g2Psi = g2Psi;
parts.etaX = etaX;
parts.psiX = psiX;
parts.order = "Euler_free_surface_through_cubic";
parts.physicalH3Retained = true;
parts.g0Symbol = g0Symbol;
end
