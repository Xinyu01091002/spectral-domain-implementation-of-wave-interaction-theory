% Regression for the MF12 phase-locked to Janssen target-coordinate map.
%
% The direct MF12 all-distinct storage order changes nontrivially once a
% fourth primary mode is present.  For N=2,3,4, every extracted coordinate
% must equal the independently evaluated stationary Zakharov coordinate,
% and its eta-derived value must reconstruct the MF12 phi coefficient.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 1;
h = 100;
kAll = [0.8, 1.0, 1.3, 1.5];
aAll = [0.030, 0.024, 0.019, 0.015];
bAll = [0.004, -0.003, 0.002, -0.001];

coordinateTolerance = 1e-8;
phiTolerance = 5e-12;

for N = 2:4
    k = kAll(1:N);
    a = aAll(1:N);
    b = bAll(1:N);
    coeffs = mf12_direct_coefficients(3, g, h, a, b, ...
        k, zeros(size(k)), 0, 0);
    entries = mf12_to_janssen_target_coordinates_deepwater_1d(coeffs);

    expectedCount = N .* (N - 1) ...
        + N .* (N - 1) .* (N - 2) ./ 2;
    assert(numel(entries) == expectedCount, ...
        'mf12_to_janssen:entryCount', ...
        'N=%d returned %d entries; expected %d.', ...
        N, numel(entries), expectedCount);

    coordinate = [entries.coordinate];
    stationary = [entries.stationaryCoordinate];
    coordinateRelativeError = max(abs(coordinate - stationary) ...
        ./ max(1, abs(stationary)));
    phiResidual = max(abs([entries.phiResidual]));

    fprintf(['N=%d entries=%d coordinate/stationary max relative error: ', ...
        '%.3e; phi residual: %.3e\n'], ...
        N, numel(entries), coordinateRelativeError, phiResidual);
    assert(coordinateRelativeError < coordinateTolerance, ...
        'mf12_to_janssen:coordinateMismatch', ...
        'N=%d coordinate mismatch is %.3e.', N, coordinateRelativeError);
    assert(phiResidual < phiTolerance, ...
        'mf12_to_janssen:phiResidual', ...
        'N=%d phi residual is %.3e.', N, phiResidual);
end

fprintf(['PASS: MF12-to-Janssen target coordinates and phi reconstruction ', ...
    'agree for N=2,3,4.\n']);
