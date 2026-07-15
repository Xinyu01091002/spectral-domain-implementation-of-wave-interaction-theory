% Regression: all-distinct MF12 transfers must not depend on unrelated modes.
%
% A target built from physical modes {1,2,4} must have the same transfer
% coefficients whether it is evaluated as part of an N=4 spectrum or as an
% isolated N=3 subset.  This catches row-major/column-major pair lookup
% mismatches in the n +/- m +/- p forcing inputs.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 9.81;
h = 2.4;
a4 = [0.021, -0.016, 0.012, 0.009];
b4 = [0.004, 0.006, -0.003, 0.005];
kx4 = [0.71, 1.17, 1.89, 2.77];
ky4 = zeros(size(kx4));
subset = [1, 2, 4];

direct4 = mf12_direct_coefficients(3, g, h, a4, b4, kx4, ky4, 0, 0);
direct3 = mf12_direct_coefficients(3, g, h, a4(subset), b4(subset), ...
    kx4(subset), ky4(subset), 0, 0);

directError = compare_signed_triplet(direct4, direct3, kx4(subset), ...
    {'G_npmpp', 'F_npmpp', 'mu_npmpp', 'A_npmpp', 'B_npmpp'});

spectral4 = mf12_spectral_coefficients(3, g, h, a4, b4, kx4, ky4, 0, 0);
spectral3 = mf12_spectral_coefficients(3, g, h, a4(subset), b4(subset), ...
    kx4(subset), ky4(subset), 0, 0);

targetPlus = sum(kx4(subset));
idx4 = find_unique_target(spectral4.kx_npmpp, targetPlus);
idx3 = find_unique_target(spectral3.kx_npmpp, targetPlus);
spectralError = compare_fields(spectral4, idx4, spectral3, idx3, ...
    {'G_npmpp', 'F_npmpp', 'mu_npmpp', 'A_npmpp', 'B_npmpp'});

tol = 2e-11;
fprintf('N=4 direct signed-triplet subset max relative error: %.3e\n', directError);
fprintf('N=4 spectral +++ subset max relative error: %.3e\n', spectralError);
assert(directError < tol, ...
    'mf12_pair_lookup:directMismatch', ...
    'Direct all-distinct transfers depend on an unrelated fourth mode.');
assert(spectralError < tol, ...
    'mf12_pair_lookup:spectralMismatch', ...
    'Spectral +++ transfer depends on an unrelated fourth mode.');

fprintf('PASS: N>=4 all-distinct pair lookup uses the retained row-wise pair order.\n');

function maxError = compare_signed_triplet(fullCoeffs, subsetCoeffs, k, fields)
maxError = 0;
for signM = [1, -1]
    for signP = [1, -1]
        target = k(1) + signM .* k(2) + signP .* k(3);
        idxFull = find_unique_target(fullCoeffs.kx_npmpp, target);
        idxSubset = find_unique_target(subsetCoeffs.kx_npmpp, target);
        maxError = max(maxError, compare_fields(fullCoeffs, idxFull, ...
            subsetCoeffs, idxSubset, fields));
    end
end
end

function maxError = compare_fields(left, idxLeft, right, idxRight, fields)
maxError = 0;
for q = 1:numel(fields)
    name = fields{q};
    lv = left.(name)(idxLeft);
    rv = right.(name)(idxRight);
    scale = max([1, abs(lv), abs(rv)]);
    maxError = max(maxError, abs(lv - rv) ./ scale);
end
end

function idx = find_unique_target(values, target)
scale = max(1, abs(target));
idx = find(abs(values(:) - target) < 5e-13 .* scale);
assert(numel(idx) == 1, ...
    'mf12_pair_lookup:targetMultiplicity', ...
    'Expected one branch at K=%.16g, found %d.', target, numel(idx));
end
