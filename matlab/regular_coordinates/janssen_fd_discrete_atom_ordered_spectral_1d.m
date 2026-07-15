function [eta3, phi3, x, catalogue] = ...
    janssen_fd_discrete_atom_ordered_spectral_1d( ...
    coeffs, kp, Lx, Nx)
%JANSSEN_FINITE_DEPTH_DISCRETE_ATOM_ORDERED_TRIPLES_SPECTRAL_1D Field.
%   Reconstruct the complete finite-depth, one-conjugate cubic canonical
%   sector at t=0 for explicitly discrete primary atoms.  The coefficient
%   layer includes analytic self action, the epsilon-free finite-depth
%   cross action, and every non-diagonal ordered target.  K=0 remains a
%   recorded mass/potential-gauge mode and is not deposited.
%
%   This entry point is intentionally named DISCRETE_ATOM.  Spectrum bins
%   that approximate a continuous action density require a separate
%   Cauchy-principal-value diagonal quadrature and must not use this field
%   wrapper as a resolution-independent broadband reconstruction.

assert(isscalar(Lx) && isfinite(Lx) && Lx > 0, ...
    'janssen_fd_discrete_atom_spectral:domainLength', ...
    'Lx must be a finite positive scalar.');
assert(isscalar(Nx) && isfinite(Nx) && Nx >= 1 && Nx == round(Nx), ...
    'janssen_fd_discrete_atom_spectral:gridSize', ...
    'Nx must be a positive integer.');

catalogue = ...
    janssen_fd_discrete_atom_ordered_coefficients_1d( ...
    coeffs, kp);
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
