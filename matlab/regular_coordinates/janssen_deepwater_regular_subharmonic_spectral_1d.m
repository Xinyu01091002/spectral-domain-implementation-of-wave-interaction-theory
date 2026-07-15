function [etaR, phiR, x, catalogue] = janssen_deepwater_regular_subharmonic_spectral_1d(coeffs, Lx, Nx, t)
%JANSSEN_DEEPWATER_REGULAR_SUBHARMONIC_SPECTRAL_1D Deep-water fixed-spectrum R.
%   Reconstructs only the regular Janssen third-order difference sector for
%   a unidirectional spectrum. It neither evaluates the phase-locked image
%   -T/detuning nor chooses a target-free coordinate. If coeffs.target_free
%   is supplied, its independent free modes are added as R+L(H); otherwise
%   H=0 and the result is R alone.
%
%   Primary input convention matches MF12: eta_1 = a*cos(theta)+b*sin(theta)
%   with theta = omega*t-k*x. The complex primary amplitude is c=a+i*b.
%   The function uses deep-water omega=sqrt(g*abs(k)); currents and finite
%   depth are deliberately outside this first regular-coordinate layer. The
%   canonical psi_R reference has phase sin(-Omega*t+K*x), hence -1i*psi_R
%   in the exp(+i*K*x) FFT convention.

required = {'a', 'b', 'kx', 'ky', 'g'};
for q = 1:numel(required)
    assert(isfield(coeffs, required{q}), ...
        'janssen_regular:missingField', 'coeffs is missing field %s.', required{q});
end

g = coeffs.g;
kx = coeffs.kx(:).';
ky = coeffs.ky(:).';
c = coeffs.a(:).' + 1i .* coeffs.b(:).';
N = numel(c);
assert(numel(kx) == N && numel(ky) == N, ...
    'janssen_regular:shapeMismatch', 'a, b, kx, and ky must have equal length.');
assert(all(abs(ky) < 1e-12), ...
    'janssen_regular:unidirectionalOnly', 'This regular-coordinate layer currently supports ky=0 only.');

omega = sqrt(g .* abs(kx));
targetFree = parse_target_free(coeffs, g);
baseCount = N * (N - 1) + N * (N - 1) * (N - 2) / 2;
modeK = zeros(baseCount + targetFree.count, 1);
modeOmega = zeros(size(modeK));
modeEta = complex(zeros(size(modeK)));
modePhi = complex(zeros(size(modeK)));
modeKind = strings(size(modeK));
count = 0;

for i = 1:N
    for j = 1:N
        if i == j
            continue;
        end
        target = 2 .* kx(i) - kx(j);
        if abs(target) < 1e-12
            % The k=0 mass/potential-gauge mode is not a gravity-wave
            % canonical oscillator and must be handled separately.
            continue;
        end
        r = janssen_deepwater_repeated_r_1d(kx(i), kx(j), g);
        count = count + 1;
        amplitude = c(i)^2 .* conj(c(j));
        modeK(count) = r.target;
        modeOmega(count) = 2 .* omega(i) - omega(j);
        modeEta(count) = r.eta .* amplitude;
        modePhi(count) = -1i .* r.phiS .* amplitude;
        modeKind(count) = "repeated";
    end
end

for q = 1:targetFree.count
    count = count + 1;
    modeK(count) = targetFree.kx(q);
    modeOmega(count) = targetFree.omega(q);
    modeEta(count) = targetFree.etaAmplitude(q);
    modePhi(count) = targetFree.phiAmplitude(q);
    modeKind(count) = "target_free";
end

for negativeIndex = 1:N
    positiveIndices = setdiff(1:N, negativeIndex);
    for ia = 1:(numel(positiveIndices) - 1)
        i = positiveIndices(ia);
        for ib = (ia + 1):numel(positiveIndices)
            j = positiveIndices(ib);
            target = kx(i) + kx(j) - kx(negativeIndex);
            if abs(target) < 1e-12
                continue;
            end
            r = janssen_deepwater_distinct_r_1d(kx(i), kx(j), kx(negativeIndex), g);
            count = count + 1;
            amplitude = c(i) .* c(j) .* conj(c(negativeIndex));
            modeK(count) = r.target;
            modeOmega(count) = omega(i) + omega(j) - omega(negativeIndex);
            modeEta(count) = r.eta .* amplitude;
            modePhi(count) = -1i .* r.phiS .* amplitude;
            modeKind(count) = "distinct";
        end
    end
end

modeK = modeK(1:count);
modeOmega = modeOmega(1:count);
modeEta = modeEta(1:count) .* exp(-1i .* modeOmega(1:count) .* t);
modePhi = modePhi(1:count) .* exp(-1i .* modeOmega(1:count) .* t);
modeKind = modeKind(1:count);

specEta = deposit_1d(modeK, modeEta, Lx, Nx);
specPhi = deposit_1d(modeK, modePhi, Lx, Nx);
etaR = real(ifft(specEta)) .* Nx;
phiR = real(ifft(specPhi)) .* Nx;
x = (0:Nx-1) .* (Lx / Nx);

catalogue.kx = modeK;
catalogue.omega = modeOmega;
catalogue.etaCoefficient = modeEta;
catalogue.phiCoefficient = modePhi;
catalogue.kind = modeKind;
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

function targetFree = parse_target_free(coeffs, g)
targetFree.count = 0;
targetFree.kx = zeros(0, 1);
targetFree.omega = zeros(0, 1);
targetFree.etaAmplitude = complex(zeros(0, 1));
targetFree.phiAmplitude = complex(zeros(0, 1));
if ~isfield(coeffs, 'target_free') || isempty(coeffs.target_free)
    return;
end

tf = coeffs.target_free;
required = {'kx', 'ky', 'hC', 'hS'};
for q = 1:numel(required)
    assert(isfield(tf, required{q}), ...
        'janssen_regular:targetFreeMissingField', ...
        'target_free is missing field %s.', required{q});
end

targetFree.kx = tf.kx(:);
ky = tf.ky(:);
hC = tf.hC(:);
hS = tf.hS(:);
targetFree.count = numel(targetFree.kx);
assert(numel(ky) == targetFree.count && numel(hC) == targetFree.count && ...
    numel(hS) == targetFree.count && all(abs(ky) < 1e-12), ...
    'janssen_regular:targetFreeShape', ...
    'target_free must be unidirectional and have equal-length fields.');
assert(all(abs(targetFree.kx) > 0), ...
    'janssen_regular:targetFreeZeroMode', 'target_free cannot contain kx=0.');

if isfield(tf, 'omega') && ~isempty(tf.omega)
    targetFree.omega = tf.omega(:);
    assert(numel(targetFree.omega) == targetFree.count, ...
        'janssen_regular:targetFreeOmegaShape', 'target_free.omega has the wrong length.');
else
    targetFree.omega = sqrt(g .* abs(targetFree.kx));
end
targetFree.etaAmplitude = hC + 1i .* hS;

if isfield(tf, 'pC') || isfield(tf, 'pS')
    assert(isfield(tf, 'pC') && isfield(tf, 'pS'), ...
        'janssen_regular:targetFreePotentialPair', ...
        'target_free pC and pS must be provided together.');
    pC = tf.pC(:);
    pS = tf.pS(:);
    assert(numel(pC) == targetFree.count && numel(pS) == targetFree.count, ...
        'janssen_regular:targetFreePotentialShape', ...
        'target_free pC and pS have the wrong length.');
    targetFree.phiAmplitude = 1i .* (pC + 1i .* pS);
else
    mu = -targetFree.omega ./ abs(targetFree.kx);
    targetFree.phiAmplitude = 1i .* mu .* targetFree.etaAmplitude;
end
end
