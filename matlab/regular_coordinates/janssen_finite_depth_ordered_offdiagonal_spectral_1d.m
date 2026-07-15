function [eta3, phi3, x, catalogue] = ...
    janssen_finite_depth_ordered_offdiagonal_spectral_1d( ...
    coeffs, kp, Lx, Nx)
%JANSSEN_FINITE_DEPTH_ORDERED_OFFDIAGONAL_SPECTRAL_1D Field at t=0.
%   Reconstruct only the finite-depth ordered one-conjugate off-diagonal
%   cubic catalogue.  Action-diagonal terms and K=0 mean/gauge terms remain
%   excluded by the coefficient layer and are not supplied here.

assert(isscalar(Lx) && isfinite(Lx) && Lx > 0, ...
    'janssen_fd_ordered_offdiagonal_spectral:domainLength', ...
    'Lx must be a finite positive scalar.');
assert(isscalar(Nx) && isfinite(Nx) && Nx >= 1 && Nx == round(Nx), ...
    'janssen_fd_ordered_offdiagonal_spectral:gridSize', ...
    'Nx must be a positive integer.');

catalogue = ...
    janssen_finite_depth_ordered_offdiagonal_coefficients_1d(coeffs, kp);
specEta = deposit_1d(catalogue.kx, catalogue.etaCoefficient, Lx, Nx);
specPhi = deposit_1d(catalogue.kx, catalogue.phiCoefficient, Lx, Nx);
eta3 = real(ifft(specEta)) .* Nx;
phi3 = real(ifft(specPhi)) .* Nx;
x = (0:Nx-1) .* (Lx ./ Nx);
end

function spectrum = deposit_1d(k, values, Lx, Nx)
dk = 2 .* pi ./ Lx;
u = k(:) ./ dk;
values = values(:);
base = floor(u);
fraction = u - base;
tolerance = 1e-12;
fraction(abs(fraction) < tolerance) = 0;
fraction(abs(fraction - 1) < tolerance) = 1;
indices = [mod(base, Nx) + 1; mod(base + 1, Nx) + 1];
weights = [1 - fraction; fraction];
spectrum = accumarray(indices, [values .* weights(1:numel(values)); ...
    values .* weights(numel(values)+1:end)], [Nx, 1], @sum, 0);
end
