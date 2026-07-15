function [eta, phiS, x, catalogue] = janssen_deepwater_evolved_subharmonic_spectral_1d(coeffs, Lx, Nx, t)
%JANSSEN_DEEPWATER_EVOLVED_SUBHARMONIC_SPECTRAL_1D Finite-time third-order targets.
%   Deep-water, unidirectional, third-order difference-frequency surface
%   reconstruction with a zero independent target coordinate at t=0.
%
%   For every non-diagonal repeated or all-distinct target, the result is
%
%       R exp(-i Omega t)
%       - (mapping*T/delta) [exp(-i Omega t)-exp(-i omega_s t)],
%
%   where delta=omega_s-Omega.  The second line is the finite-time Duhamel
%   response, not the stationary MF12 phase-locked particular solution.
%   It retains the phase-locked contribution at t>0, satisfies D(0)=0,
%   and is evaluated with expm1 so its delta -> 0 limit is finite.
%
%   This layer intentionally excludes resonant diagonal carrier-band terms
%   (k_i+k_j-k_i and k_i+k_i-k_i).  Those belong to the four-wave normal
%   form/action-amplitude map and require a separate treatment.

required = {'a', 'b', 'kx', 'ky', 'g'};
for q = 1:numel(required)
    assert(isfield(coeffs, required{q}), ...
        'janssen_evolved:missingField', 'coeffs is missing field %s.', required{q});
end

g = coeffs.g;
kx = coeffs.kx(:).';
ky = coeffs.ky(:).';
c = coeffs.a(:).' + 1i .* coeffs.b(:).';
N = numel(c);
assert(numel(kx) == N && numel(ky) == N, ...
    'janssen_evolved:shapeMismatch', 'a, b, kx, and ky must have equal length.');
assert(all(abs(ky) < 1e-12), ...
    'janssen_evolved:unidirectionalOnly', 'This layer currently supports ky=0 only.');

omega = @(k) sqrt(g .* abs(k));
f = @(k) sqrt(omega(k) ./ (2 .* g));
h = @(k) sqrt(g ./ (2 .* omega(k)));

% N(N-1) repeated plus N choose 3 all-distinct targets.
maxCount = N * (N - 1) + N * (N - 1) * (N - 2) / 2;
kTarget = zeros(maxCount, 1);
omegaForced = zeros(maxCount, 1);
omegaFree = zeros(maxCount, 1);
etaR = complex(zeros(maxCount, 1));
etaD = complex(zeros(maxCount, 1));
phiR = complex(zeros(maxCount, 1));
phiD = complex(zeros(maxCount, 1));
kind = strings(maxCount, 1);
count = 0;

for i = 1:N
    for j = 1:N
        if i == j
            continue;
        end
        ks = 2 .* kx(i) - kx(j);
        if abs(ks) < 1e-12
            continue;
        end
        amplitude = c(i).^2 .* conj(c(j));
        omegaS = omega(ks);
        omegaOmega = 2 .* omega(kx(i)) - omega(kx(j));
        delta = omegaS - omegaOmega;
        r = janssen_deepwater_repeated_r_1d(kx(i), kx(j), g);
        tk = janssen_deepwater_t_1d(ks, kx(j), kx(i), kx(i), g);
        factor = 4 .* f(kx(i)).^2 .* f(kx(j));
        [eR, eD, pR, pD] = target_terms(r.eta, r.phiS, ...
            f(ks) ./ factor, h(ks) ./ factor, tk.value, delta, ...
            omegaOmega, omegaS, amplitude, t);
        count = count + 1;
        [kTarget(count), omegaForced(count), omegaFree(count), etaR(count), ...
            etaD(count), phiR(count), phiD(count), kind(count)] = ...
            deal(ks, omegaOmega, omegaS, eR, eD, pR, pD, "repeated");
    end
end

for negativeIndex = 1:N
    positiveIndices = setdiff(1:N, negativeIndex);
    for ia = 1:(numel(positiveIndices) - 1)
        i = positiveIndices(ia);
        for ib = (ia + 1):numel(positiveIndices)
            j = positiveIndices(ib);
            ks = kx(i) + kx(j) - kx(negativeIndex);
            if abs(ks) < 1e-12
                continue;
            end
            amplitude = c(i) .* c(j) .* conj(c(negativeIndex));
            omegaS = omega(ks);
            omegaOmega = omega(kx(i)) + omega(kx(j)) - omega(kx(negativeIndex));
            delta = omegaS - omegaOmega;
            r = janssen_deepwater_distinct_r_1d(kx(i), kx(j), kx(negativeIndex), g);
            tk = janssen_deepwater_t_1d(ks, kx(negativeIndex), kx(i), kx(j), g);
            factor = 2 .* f(kx(i)) .* f(kx(j)) .* f(kx(negativeIndex));
            [eR, eD, pR, pD] = target_terms(r.eta, r.phiS, ...
                f(ks) ./ factor, h(ks) ./ factor, tk.value, delta, ...
                omegaOmega, omegaS, amplitude, t);
            count = count + 1;
            [kTarget(count), omegaForced(count), omegaFree(count), etaR(count), ...
                etaD(count), phiR(count), phiD(count), kind(count)] = ...
                deal(ks, omegaOmega, omegaS, eR, eD, pR, pD, "distinct");
        end
    end
end

kTarget = kTarget(1:count);
omegaForced = omegaForced(1:count);
omegaFree = omegaFree(1:count);
etaR = etaR(1:count);
etaD = etaD(1:count);
phiR = phiR(1:count);
phiD = phiD(1:count);
kind = kind(1:count);

specEta = deposit_1d(kTarget, etaR + etaD, Lx, Nx);
specPhi = deposit_1d(kTarget, phiR + phiD, Lx, Nx);
eta = real(ifft(specEta)) .* Nx;
phiS = real(ifft(specPhi)) .* Nx;
x = (0:Nx - 1) .* (Lx / Nx);

catalogue.kx = kTarget;
catalogue.omega_forced = omegaForced;
catalogue.omega_free = omegaFree;
catalogue.eta_R = etaR;
catalogue.eta_Duhamel = etaD;
catalogue.phi_R = phiR;
catalogue.phi_Duhamel = phiD;
catalogue.kind = kind;
end

function [etaR, etaD, phiR, phiD] = target_terms(rEta, rPhi, etaMap, phiMap, T, delta, omegaForced, omegaFree, amplitude, t)
etaR = rEta .* amplitude .* exp(-1i .* omegaForced .* t);
phiR = -1i .* rPhi .* amplitude .* exp(-1i .* omegaForced .* t);

% -T/delta [exp(-i Omega t)-exp(-i omega_s t)] in a stable form.
timeFactor = exp(-1i .* omegaFree .* t) .* expm1_over_delta(1i .* delta .* t, delta, t);
etaD = -etaMap .* T .* amplitude .* timeFactor;
phiD = 1i .* phiMap .* T .* amplitude .* timeFactor;
end

function value = expm1_over_delta(z, delta, t)
if abs(delta) < 1e-10
    % expm1(i delta t)/delta -> i t.
    value = 1i .* t;
else
    value = expm1(z) ./ delta;
end
end

function spectrum = deposit_1d(k, values, Lx, Nx)
dk = 2 .* pi ./ Lx;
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
    values .* weights(numel(values) + 1:end)], [Nx, 1], @sum, 0);
end
