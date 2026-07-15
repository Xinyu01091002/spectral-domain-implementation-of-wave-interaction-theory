function split = mf12_subharmonic_split(coeffs)
%MF12_SUBHARMONIC_SPLIT Diagnose phase-locked third-order subharmonics.
%   This function does not regularize or alter MF12 coefficients. It exposes
%   the target boundary-value denominator beta and the numerator recovered as
%   beta*G or beta*F for every retained third-order difference branch.
%
%   A future regularized reconstruction must supply an independently derived
%   target-coordinate convention. In particular, entries.regular_G and
%   entries.regular_F are intentionally not inferred here.

required = {'N', 'G_np2m', 'F_np2m', 'beta_np2m', ...
    'G_2npm', 'F_2npm', 'beta_2npm', ...
    'G_npmpp', 'F_npmpp', 'beta_npmpp'};
for q = 1:numel(required)
    assert(isfield(coeffs, required{q}), ...
        'mf12_subharmonic_split:missingField', ...
        'Missing coefficient field: %s', required{q});
end

entries = struct('family', {}, 'index', {}, 'n', {}, 'm', {}, 'p', {}, ...
    'sign_m', {}, 'sign_p', {}, 'beta', {}, 'G_phase_locked', {}, ...
    'F_phase_locked', {}, 'forcing_G', {}, 'forcing_F', {});

pairIndex = 0;
for n = 1:coeffs.N
    for m = (n + 1):coeffs.N
        pairIndex = pairIndex + 1;
        entries(end + 1) = make_entry('n-2m', 2 * pairIndex, n, m, NaN, ...
            -1, NaN, coeffs.beta_np2m, coeffs.G_np2m, coeffs.F_np2m); %#ok<AGROW>
        entries(end + 1) = make_entry('2n-m', 2 * pairIndex, n, m, NaN, ...
            -1, NaN, coeffs.beta_2npm, coeffs.G_2npm, coeffs.F_2npm); %#ok<AGROW>
    end
end

tripleIndex = 0;
for n = 1:coeffs.N
    for m = (n + 1):coeffs.N
        for signM = [1, -1]
            for p = (m + 1):coeffs.N
                for signP = [1, -1]
                    tripleIndex = tripleIndex + 1;
                    if signM == 1 && signP == 1
                        continue;
                    end
                    entries(end + 1) = make_entry('n+/-m+/-p', tripleIndex, ...
                        n, m, p, signM, signP, coeffs.beta_npmpp, ...
                        coeffs.G_npmpp, coeffs.F_npmpp); %#ok<AGROW>
                end
            end
        end
    end
end

split.entries = entries;
split.description = ['Each entry is an unmodified MF12 phase-locked ', ...
    'coefficient and its own recovered pre-division numerator.'];
split.regularization_status = ['Diagnostic only: no regular term is ', ...
    'defined without an independent target-coordinate convention.'];

end

function entry = make_entry(family, index, n, m, p, signM, signP, beta, G, F)
entry.family = family;
entry.index = index;
entry.n = n;
entry.m = m;
entry.p = p;
entry.sign_m = signM;
entry.sign_p = signP;
entry.beta = beta(index);
entry.G_phase_locked = G(index);
entry.F_phase_locked = F(index);
entry.forcing_G = entry.beta * entry.G_phase_locked;
entry.forcing_F = entry.beta * entry.F_phase_locked;
end
