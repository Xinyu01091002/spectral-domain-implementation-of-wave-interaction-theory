function [etaD, phiD, x, catalogue] = ...
    janssen_deepwater_diagonal_action_spectral_1d(coeffs, Lx, Nx)
%JANSSEN_DEEPWATER_DIAGONAL_ACTION_SPECTRAL_1D Janssen primary action map.
%   Deep-water, positive-k, unidirectional cubic diagonal contribution of
%   the continuous (lambda=0) Janssen canonical transform.  It is the
%   B^(2)_{i,j,j,i} plus B^(3)_{-i,i,j,j} action channel, with the two
%   distinct j placements included for i~=j.
%
%   For c_i=a_i+i*b_i and omega_i=sqrt(g*k_i), the complex elevation
%   coefficient deposited at +k_i is
%
%     dEta_i = c_i[-k_i^2|c_i|^2/8
%                    - k_i^2 sum_{j~=i}|c_j|^2/4].
%
%   The potential is deposited as -i*dPhi_i, with
%
%     dPhi_i = c_i[-3 k_i omega_i |c_i|^2/8
%       - k_i omega_i/4 sum_{j~=i}|c_j|^2(1+2 omega_j/omega_i)].
%
%   The self coefficients are the single-wave Janssen limit.  The cross
%   coefficients are the continuous four-index action limit; they are not
%   obtained by applying the linear eta-to-psi relation to dEta.

required = {'a', 'b', 'kx', 'ky', 'g'};
for q = 1:numel(required)
    assert(isfield(coeffs, required{q}), ...
        'janssen_diagonal:missingField', ...
        'coeffs is missing field %s.', required{q});
end

c = coeffs.a(:).' + 1i .* coeffs.b(:).';
k = coeffs.kx(:).';
ky = coeffs.ky(:).';
assert(numel(c) == numel(k) && numel(c) == numel(ky), ...
    'janssen_diagonal:shapeMismatch', ...
    'a, b, kx, and ky must have equal lengths.');
assert(all(isfinite(k) & k > 0) && all(abs(ky) < 1e-12), ...
    'janssen_diagonal:scope', ...
    'Only finite positive, unidirectional kx values are supported.');

g = coeffs.g;
omega = sqrt(g .* k);
action = abs(c).^2;
weightedAction = sum(omega .* action);

selfEta = -(k.^2 ./ 8) .* action;
crossEta = -(k.^2 ./ 4) .* (sum(action) - action);
etaCoefficient = c .* (selfEta + crossEta);

selfPhi = -(3 .* k .* omega ./ 8) .* action;
crossWeightedAction = (sum(action) - action) + ...
    2 .* (weightedAction - omega .* action) ./ omega;
crossPhi = -(k .* omega ./ 4) .* crossWeightedAction;
phiSCoefficient = c .* (selfPhi + crossPhi);

specEta = deposit_1d(k, etaCoefficient, Lx, Nx);
specPhi = deposit_1d(k, -1i .* phiSCoefficient, Lx, Nx);
etaD = real(ifft(specEta)) .* Nx;
phiD = real(ifft(specPhi)) .* Nx;
x = (0:Nx-1) .* (Lx / Nx);

catalogue.kx = k(:);
catalogue.omega = omega(:);
catalogue.etaCoefficient = etaCoefficient(:);
catalogue.phiSCoefficient = phiSCoefficient(:);
catalogue.selfEtaCoefficient = (c .* selfEta).';
catalogue.crossEtaCoefficient = (c .* crossEta).';
catalogue.selfPhiSCoefficient = (c .* selfPhi).';
catalogue.crossPhiSCoefficient = (c .* crossPhi).';
catalogue.gauge = "janssen_continuous_deepwater_1d";
end

function spectrum = deposit_1d(k, values, Lx, Nx)
dk = 2 * pi / Lx;
u = k(:) ./ dk;
values = values(:);
valid = isfinite(u) & isfinite(values);
u = u(valid);
values = values(valid);

base = floor(u);
fraction = u - base;
tol = 1e-12;
fraction(abs(fraction) < tol) = 0;
fraction(abs(fraction - 1) < tol) = 1;
indices = [mod(base, Nx) + 1; mod(base + 1, Nx) + 1];
weights = [1 - fraction; fraction];
spectrum = accumarray(indices, [values .* weights(1:numel(values)); ...
    values .* weights(numel(values)+1:end)], [Nx, 1], @sum, 0);
end
