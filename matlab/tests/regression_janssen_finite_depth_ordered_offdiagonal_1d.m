% Regression: finite-depth ordered off-diagonal one-conjugate catalogue.
%
% N=2 and N=3 catalogues are compared with the existing repeated and
% all-distinct R_h partition.  The cases include negative K and an omitted
% K=0 target.  At h=Inf every retained raw item is compared with the
% non-diagonal subset of the established deep-water ordered catalogue.

scriptDirectory = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(scriptDirectory);
run(fullfile(matlabDirectory, 'setup_paths.m'));
addpath(genpath(matlabDirectory));

g = 9.81;
kp = 1;
depthValues = [0.6, 1, 5, 20];
cases = { ...
    struct('name', "N2-retrograde", 'k', [1, 2.6], ...
        'a', [0.011, -0.007], 'b', [0.002, 0.0013]), ...
    struct('name', "N2-zero", 'k', [0.8, 1.6], ...
        'a', [0.010, -0.006], 'b', [-0.0015, 0.001]), ...
    struct('name', "N3-signed", 'k', [0.8, 1, 2.4], ...
        'a', [0.009, -0.0065, 0.004], ...
        'b', [0.0018, 0.0011, -0.0009]) ...
    };

maximumPartitionError = 0;
for caseIndex = 1:numel(cases)
    cfg = cases{caseIndex};
    N = numel(cfg.k);
    for depthIndex = 1:numel(depthValues)
        coeffs = make_coeffs(cfg, g, depthValues(depthIndex) ./ kp);
        catalogue = ...
            janssen_finite_depth_ordered_offdiagonal_coefficients_1d( ...
            coeffs, kp);
        [referenceK, referenceEta, referencePhi] = ...
            partition_reference(coeffs);

        assert(numel(catalogue.kx) == numel(referenceK), ...
            'janssen_fd_ordered_offdiagonal_regression:targetCount', ...
            '%s has the wrong number of aggregated targets.', cfg.name);
        targetError = max_or_zero(abs(catalogue.kx-referenceK));
        etaError = max_or_zero(abs( ...
            catalogue.etaCoefficient-referenceEta));
        phiError = max_or_zero(abs( ...
            catalogue.phiCoefficient-referencePhi));
        partitionError = max([targetError, etaError, phiError]);
        maximumPartitionError = max(maximumPartitionError, partitionError);

        allKinds = [catalogue.raw.kind; catalogue.omittedZero.kind];
        expectedRepeated = N .* (N - 1);
        expectedDistinct = N .* (N - 1) .* (N - 2);
        expectedDiagonal = 2 .* N.^2 - N;
        expectedOffdiagonal = N .* (N - 1).^2;
        expectedZero = brute_force_offdiagonal_zero_count(cfg.k);
        actualCounts = [sum(allKinds == "repeated"), ...
            sum(allKinds == "distinct_ordered"), ...
            catalogue.skippedDiagonalCount, ...
            catalogue.offdiagonalOrderedTripleCount];
        expectedCounts = [expectedRepeated, expectedDistinct, ...
            expectedDiagonal, expectedOffdiagonal];
        countsCorrect = isequal(actualCounts, expectedCounts);
        assert(countsCorrect, ...
            'janssen_fd_ordered_offdiagonal_regression:counts', ...
            '%s ordered sector counts are incorrect.', cfg.name);
        accountedFor = catalogue.retainedOrderedTripleCount + ...
            catalogue.omittedZeroCount == expectedOffdiagonal;
        assert(accountedFor && catalogue.omittedZeroCount == expectedZero, ...
            'janssen_fd_ordered_offdiagonal_regression:zeroCount', ...
            '%s did not account for each off-diagonal K=0 target.', cfg.name);
        assert(partitionError < 3e-12, ...
            'janssen_fd_ordered_offdiagonal_regression:partition', ...
            '%s differs from the repeated/all-distinct partition.', cfg.name);

        if cfg.name == "N2-zero"
            zeroIdentity = catalogue.omittedZeroCount == 1 && ...
                catalogue.omittedZero.i == 1 && ...
                catalogue.omittedZero.j == 1 && ...
                catalogue.omittedZero.l == 2;
            assert(zeroIdentity, ...
                'janssen_fd_ordered_offdiagonal_regression:zeroIdentity', ...
                'The ordered K=0 triple (1,1,2) was not recorded.');
        else
            assert(any(catalogue.raw.kx < 0), ...
                'janssen_fd_ordered_offdiagonal_regression:negativeTarget', ...
                '%s must retain at least one negative-K target.', cfg.name);
        end

        fprintf(['%s k_p*d=%4.1f: retained=%d K0=%d diagonalSkipped=%d ', ...
            'partitionError=%.3e\n'], cfg.name, depthValues(depthIndex), ...
            catalogue.retainedOrderedTripleCount, ...
            catalogue.omittedZeroCount, catalogue.skippedDiagonalCount, ...
            partitionError);
    end
end

maximumDeepRawError = 0;
for caseIndex = 1:numel(cases)
    cfg = cases{caseIndex};
    coeffs = make_coeffs(cfg, g, inf);
    finiteBoundary = ...
        janssen_finite_depth_ordered_offdiagonal_coefficients_1d( ...
        coeffs, kp);
    deepCatalogue = ...
        janssen_deepwater_canonical_t0_ordered_triple_coefficients_1d( ...
        coeffs);
    keep = ~startsWith(deepCatalogue.raw.kind, "diagonal");

    indexError = max_or_zero(abs([finiteBoundary.raw.i; ...
        finiteBoundary.raw.j; finiteBoundary.raw.l] - ...
        [deepCatalogue.raw.i(keep); deepCatalogue.raw.j(keep); ...
        deepCatalogue.raw.l(keep)]));
    kError = max_or_zero(abs( ...
        finiteBoundary.raw.kx-deepCatalogue.raw.kx(keep)));
    omegaError = max_or_zero(abs(finiteBoundary.raw.omegaCombination - ...
        deepCatalogue.raw.omegaCombination(keep)));
    etaError = max_or_zero(abs(finiteBoundary.raw.etaCoefficient - ...
        deepCatalogue.raw.etaCoefficient(keep)));
    phiError = max_or_zero(abs(finiteBoundary.raw.phiSCoefficient - ...
        deepCatalogue.raw.phiSCoefficient(keep)));
    kindMatches = isequal(finiteBoundary.raw.kind, ...
        deepCatalogue.raw.kind(keep));
    maximumDeepRawError = max(maximumDeepRawError, ...
        max([indexError, kError, omegaError, etaError, phiError]));
    assert(kindMatches && maximumDeepRawError < 3e-12, ...
        'janssen_fd_ordered_offdiagonal_regression:deepRaw', ...
        '%s h=Inf raw catalogue differs from deep water.', cfg.name);
    assert(finiteBoundary.omittedZeroCount == ...
        deepCatalogue.omittedZeroCount, ...
        'janssen_fd_ordered_offdiagonal_regression:deepZero', ...
        '%s h=Inf K=0 audit differs from deep water.', cfg.name);
end

rejected = false;
try
    coeffs = make_coeffs(cases{1}, g, 0.599 ./ kp);
    janssen_finite_depth_ordered_offdiagonal_coefficients_1d( ...
        coeffs, kp);
catch exception
    rejected = strcmp(exception.identifier, ...
        'janssen_fd_ordered_offdiagonal:depthScope');
end
assert(rejected, ...
    'janssen_fd_ordered_offdiagonal_regression:depthScope', ...
    'The catalogue did not reject k_p*d < 0.6.');

fprintf(['max repeated/all-distinct partition error=%.3e; ', ...
    'h=Inf deep raw error=%.3e\n'], ...
    maximumPartitionError, maximumDeepRawError);
fprintf(['PASS: finite-depth ordered off-diagonal catalogue preserves ', ...
    'the 1/4 normalization without implementing diagonal terms.\n']);

function coeffs = make_coeffs(cfg, g, h)
coeffs = struct('g', g, 'h', h, 'a', cfg.a, 'b', cfg.b, ...
    'kx', cfg.k, 'ky', zeros(size(cfg.k)));
end

function [targetK, eta, phi] = partition_reference(coeffs)
k = coeffs.kx(:).';
c = coeffs.a(:).' + 1i .* coeffs.b(:).';
N = numel(k);
target = zeros(0, 1);
eta = complex(zeros(0, 1));
phi = complex(zeros(0, 1));
tolerance = 64 .* eps(max(1, max(k)));

for i = 1:N
    for ell = 1:N
        if i == ell
            continue;
        end
        currentTarget = 2 .* k(i) - k(ell);
        if all(abs(currentTarget) <= tolerance)
            continue;
        end
        rKernel = janssen_finite_depth_repeated_r_1d( ...
            k(i), k(ell), coeffs.g, coeffs.h);
        product = c(i).^2 .* conj(c(ell));
        target(end + 1, 1) = rKernel.target; %#ok<AGROW>
        eta(end + 1, 1) = rKernel.eta .* product; %#ok<AGROW>
        phi(end + 1, 1) = -1i .* rKernel.phiS .* product; %#ok<AGROW>
    end
end

for ell = 1:N
    positive = setdiff(1:N, ell);
    for first = 1:(numel(positive) - 1)
        i = positive(first);
        for second = (first + 1):numel(positive)
            j = positive(second);
            currentTarget = k(i) + k(j) - k(ell);
            if all(abs(currentTarget) <= tolerance)
                continue;
            end
            rKernel = janssen_finite_depth_all_distinct_r_1d( ...
                k(i), k(j), k(ell), coeffs.g, coeffs.h);
            product = c(i) .* c(j) .* conj(c(ell));
            target(end + 1, 1) = rKernel.target; %#ok<AGROW>
            eta(end + 1, 1) = rKernel.eta .* product; %#ok<AGROW>
            phi(end + 1, 1) = -1i .* rKernel.phiS .* product; %#ok<AGROW>
        end
    end
end
[targetK, eta, phi] = aggregate_reference(target, eta, phi);
end

function [targetK, eta, phi] = aggregate_reference(k, eta, phi)
if isempty(k)
    targetK = zeros(0, 1);
    eta = complex(zeros(0, 1));
    phi = complex(zeros(0, 1));
    return;
end
[sortedK, order] = sort(k);
sortedEta = eta(order);
sortedPhi = phi(order);
tolerance = 64 .* eps(max(1, max(abs(sortedK))));
group = cumsum([true; abs(diff(sortedK)) > tolerance]);
targetK = accumarray(group, sortedK, [], @mean);
eta = accumarray(group, sortedEta, [], @sum);
phi = accumarray(group, sortedPhi, [], @sum);
end

function count = brute_force_offdiagonal_zero_count(k)
count = 0;
for i = 1:numel(k)
    for j = 1:numel(k)
        for ell = 1:numel(k)
            if ell ~= i && ell ~= j
                count = count + ...
                    (abs(k(i)+k(j)-k(ell)) < 1e-12);
            end
        end
    end
end
end

function value = max_or_zero(values)
if isempty(values)
    value = 0;
else
    value = max(values);
end
end
