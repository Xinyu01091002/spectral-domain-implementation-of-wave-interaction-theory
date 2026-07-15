function value = janssen_finite_depth_omega_1d(k, g, h)
%JANSSEN_FINITE_DEPTH_OMEGA_1D Signed finite-depth gravity dispersion.
%   The frequency is even in the signed scalar wavenumber:
%
%     omega_h(k) = sqrt(g*|k|*tanh(|k|*h)).

assert(isscalar(g) && isfinite(g) && g > 0, ...
    'janssen_finite_depth:gravity', 'g must be a finite positive scalar.');
assert(isscalar(h) && h > 0 && (isfinite(h) || isinf(h)), ...
    'janssen_finite_depth:depth', 'h must be a positive scalar.');
assert(all(isfinite(k(:))), ...
    'janssen_finite_depth:wavenumber', 'Wavenumbers must be finite.');

magnitude = abs(k);
kh = magnitude .* h;
depthFactor = tanh(kh);
% Avoid the indeterminate product 0*Inf in the explicit deep limit.
depthFactor(magnitude == 0) = 0;
value = sqrt(g .* magnitude .* depthFactor);
end
