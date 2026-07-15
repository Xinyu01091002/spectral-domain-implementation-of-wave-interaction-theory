function entries = mf12_to_janssen_target_coordinates_deepwater_1d(coeffs)
%MF12_TO_JANSSEN_TARGET_COORDINATES_DEEPWATER_1D Invert MF12 at t=0.
%   Extracts the canonical target coordinate implicit in each non-diagonal
%   third-order MF12 difference-frequency component.  No Creamer data and
%   no time evolution are used.
%
%   For each target, MF12 supplies complex Fourier coefficients E_MF and
%   P_MF for eta and psi at t=0.  Janssen's regular coordinate map gives
%   E_R and P_R.  The remaining coordinate is obtained from
%
%       A_s = (E_MF-E_R) / M_eta,
%
%   with M_eta=f_s/(symmetry*f_i*f_j*f_l) times the primary product.  The
%   independent psi reconstruction -i*M_psi*A_s is then checked directly.
%
%   Scope: deep water, unidirectional, positive primary wavenumbers, and
%   only non-diagonal repeated/all-distinct third-order difference targets.
%   Resonant carrier-band diagonal terms are intentionally excluded.

required = {'N', 'g', 'a', 'b', 'kx', 'ky', ...
    'G_np2m', 'mu_np2m', 'A_np2m', 'B_np2m', ...
    'G_2npm', 'mu_2npm', 'A_2npm', 'B_2npm', ...
    'G_npmpp', 'mu_npmpp', 'A_npmpp', 'B_npmpp'};
for q = 1:numel(required)
    assert(isfield(coeffs, required{q}), ...
        'mf12_to_janssen:missingField', 'coeffs is missing field %s.', required{q});
end

N = coeffs.N;
g = coeffs.g;
k = coeffs.kx(:).';
assert(all(abs(coeffs.ky(:)) < 1e-12) && all(k > 0), ...
    'mf12_to_janssen:scope', ...
    'Only positive, unidirectional deep-water primary wavenumbers are supported.');
c = coeffs.a(:).' + 1i .* coeffs.b(:).';
omega = @(q) sqrt(g .* abs(q));
f = @(q) sqrt(omega(q) ./ (2 .* g));
h = @(q) sqrt(g ./ (2 .* omega(q)));

entries = struct('kind', {}, 'primary', {}, 'target', {}, 'etaMF12', {}, ...
    'phiMF12', {}, 'etaR', {}, 'phiR', {}, 'coordinate', {}, ...
    'phiResidual', {}, 'stationaryCoordinate', {});

for i = 1:N
    for j = 1:N
        if i == j
            continue;
        end
        target = 2 .* k(i) - k(j);
        if abs(target) < 1e-12
            continue;
        end
        [etaMF, phiMF] = repeated_mf12_pair(coeffs, i, j);
        r = janssen_deepwater_repeated_r_1d(k(i), k(j), g);
        product = c(i).^2 .* conj(c(j));
        etaR = r.eta .* product;
        phiR = -1i .* r.phiS .* product;
        etaMap = f(target) ./ (4 .* f(k(i)).^2 .* f(k(j))) .* product;
        phiMap = h(target) ./ (4 .* f(k(i)).^2 .* f(k(j))) .* product;
        tk = janssen_deepwater_t_1d(target, k(j), k(i), k(i), g);
        entries(end + 1) = make_entry("repeated", [i i j], target, ...
            etaMF, phiMF, etaR, phiR, etaMap, phiMap, -tk.value ./ tk.detuning); %#ok<AGROW>
    end
end

for negativeIndex = 1:N
    positive = setdiff(1:N, negativeIndex);
    for ia = 1:(numel(positive) - 1)
        i = positive(ia);
        for ib = (ia + 1):numel(positive)
            j = positive(ib);
            target = k(i) + k(j) - k(negativeIndex);
            if abs(target) < 1e-12
                continue;
            end
            [etaMF, phiMF] = distinct_mf12_pair(coeffs, i, j, negativeIndex);
            r = janssen_deepwater_distinct_r_1d(k(i), k(j), k(negativeIndex), g);
            product = c(i) .* c(j) .* conj(c(negativeIndex));
            etaR = r.eta .* product;
            phiR = -1i .* r.phiS .* product;
            etaMap = f(target) ./ (2 .* f(k(i)) .* f(k(j)) .* f(k(negativeIndex))) .* product;
            phiMap = h(target) ./ (2 .* f(k(i)) .* f(k(j)) .* f(k(negativeIndex))) .* product;
            tk = janssen_deepwater_t_1d(target, k(negativeIndex), k(i), k(j), g);
            entries(end + 1) = make_entry("distinct", [i j negativeIndex], target, ...
                etaMF, phiMF, etaR, phiR, etaMap, phiMap, -tk.value ./ tk.detuning); %#ok<AGROW>
        end
    end
end
end

function entry = make_entry(kind, primary, target, etaMF, phiMF, etaR, phiR, etaMap, phiMap, stationary)
coordinate = (etaMF - etaR) ./ etaMap;
entry.kind = kind;
entry.primary = primary;
entry.target = target;
entry.etaMF12 = etaMF;
entry.phiMF12 = phiMF;
entry.etaR = etaR;
entry.phiR = phiR;
entry.coordinate = coordinate;
entry.phiResidual = phiMF - (phiR - 1i .* phiMap .* coordinate);
entry.stationaryCoordinate = stationary;
end

function [eta, phiS] = repeated_mf12_pair(coeffs, i, j)
% Recover the coefficient for exp(+i (2 k_i-k_j) x) from MF12 storage.
if i < j
    idx = pair_index(i, j, coeffs.N);
    idx = 2 .* idx; % pm=-1
    eta = coeffs.G_2npm(idx) .* (coeffs.A_2npm(idx) + 1i .* coeffs.B_2npm(idx));
    phiS = 1i .* coeffs.mu_2npm(idx) .* (coeffs.A_2npm(idx) + 1i .* coeffs.B_2npm(idx));
else
    idx = pair_index(j, i, coeffs.N);
    idx = 2 .* idx; % pm=-1: k_j-2 k_i=-(2 k_i-k_j)
    eta = conj(coeffs.G_np2m(idx) .* (coeffs.A_np2m(idx) + 1i .* coeffs.B_np2m(idx)));
    phiS = conj(1i .* coeffs.mu_np2m(idx) .* ...
        (coeffs.A_np2m(idx) + 1i .* coeffs.B_np2m(idx)));
end
end

function [eta, phiS] = distinct_mf12_pair(coeffs, i, j, negativeIndex)
% MF12 stores only increasing triples.  The all-distinct term has a factor 2.
indices = sort([i, j, negativeIndex]);
n = indices(1); m = indices(2); p = indices(3);

if negativeIndex == p
    signM = 1; signP = -1; conjugateResult = false;
elseif negativeIndex == m
    signM = -1; signP = 1; conjugateResult = false;
else
    % n-m-p is the negative of the requested m+p-n target.
    signM = -1; signP = -1; conjugateResult = true;
end
idx = signed_triple_index(n, m, p, signM, signP, coeffs.N);
z = 2 .* coeffs.G_npmpp(idx) .* ...
    (coeffs.A_npmpp(idx) + 1i .* coeffs.B_npmpp(idx));
pz = 2i .* coeffs.mu_npmpp(idx) .* ...
    (coeffs.A_npmpp(idx) + 1i .* coeffs.B_npmpp(idx));
if conjugateResult
    eta = conj(z);
    phiS = conj(pz);
else
    eta = z;
    phiS = pz;
end
end

function idx = pair_index(i, j, N)
idx = 0;
for n = 1:N
    for m = (n + 1):N
        idx = idx + 1;
        if n == i && m == j
            return;
        end
    end
end
error('mf12_to_janssen:pairIndex', 'Requested pair was not found.');
end

function idx = signed_triple_index(i, j, k, signJ, signK, N)
% Match mf12_direct_coefficients storage exactly.  Its loop order is
% n, m, sign(m), p, sign(p), so the four signs of one sorted triple are
% not contiguous once N >= 4.
idx = 0;
for n = 1:N
    for m = (n + 1):N
        for currentSignJ = [1, -1]
            for p = (m + 1):N
                for currentSignK = [1, -1]
                    idx = idx + 1;
                    if n == i && m == j && p == k && ...
                            currentSignJ == signJ && currentSignK == signK
                        return;
                    end
                end
            end
        end
    end
end
error('mf12_to_janssen:signedTripleIndex', ...
    'Requested signed triple was not found.');
end
