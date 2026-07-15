function [eta3, phi3, x, catalogue] = ...
    janssen_deepwater_canonical_t0_ordered_triples_spectral_1d( ...
    coeffs, Lx, Nx)
%JANSSEN_DEEPWATER_CANONICAL_T0_ORDERED_TRIPLES_SPECTRAL_1D Phase-one field.
%   Reconstructs the complete one-conjugate deep-water, unidirectional
%   canonical cubic sector at t=0 from the ordered (i,j,l) coefficient
%   catalogue. The result includes the diagonal/action and regular
%   non-diagonal sectors, but excludes all-positive cubic superharmonics,
%   target_free coordinates, and K=0.

assert(isscalar(Lx) && isfinite(Lx) && Lx > 0, ...
    'janssen_ordered_t0:domainLength', ...
    'Lx must be a finite positive scalar.');
assert(isscalar(Nx) && isfinite(Nx) && Nx >= 1 && Nx == round(Nx), ...
    'janssen_ordered_t0:gridSize', ...
    'Nx must be a positive integer.');

catalogue = ...
    janssen_deepwater_canonical_t0_ordered_triple_coefficients_1d(coeffs);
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
