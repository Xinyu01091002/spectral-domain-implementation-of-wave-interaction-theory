% Verify the continuous deep-water action limit of Janssen B2 and B3.
% The paths keep the respective momentum constraints while all four labels
% remain distinct before epsilon tends to zero.  This avoids evaluating the
% zero-wavenumber intermediate state directly.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 1;
pairs = [1, 1/2; 1, 3/2; 3/2, 1; 3/2, 2; 2, 3/2];
epsilon = [1e-2; 5e-3; 2e-3; 1e-3; 5e-4];
nPair = size(pairs, 1);
etaIntercept = zeros(nPair, 1);
phiIntercept = zeros(nPair, 1);
etaExpected = zeros(nPair, 1);
phiExpected = zeros(nPair, 1);

for pairIndex = 1:nPair
    ki = pairs(pairIndex, 1);
    kj = pairs(pairIndex, 2);
    omegaI = sqrt(g * ki);
    omegaJ = sqrt(g * kj);
    etaRaw = zeros(size(epsilon));
    phiRaw = zeros(size(epsilon));

    for epsilonIndex = 1:numel(epsilon)
        e = epsilon(epsilonIndex);
        % B2_{i,j+e,j,i+e}: i+(j+e)=j+(i+e).
        b2 = janssen_deepwater_b2_1d(ki, kj + e, kj, ki + e, g);
        % B3_{-i,i+e,j,j+e}: -i+(i+e)+j=j+e.
        b3 = janssen_deepwater_b3_1d(-ki, ki + e, kj, kj + e, g);

        % One labelled action placement.  The physical coefficients follow
        % from eta_hat=f(A+A*) and psi_hat=-i*h(A-A*).
        etaRaw(epsilonIndex) = (b2.value + b3.value) / (2 * omegaJ);
        phiRaw(epsilonIndex) = (b2.value - b3.value) / ...
            (2 * omegaI * omegaJ);
    end

    etaFit = polyfit(epsilon, etaRaw, 2);
    phiFit = polyfit(epsilon, phiRaw, 2);
    etaIntercept(pairIndex) = etaFit(end);
    phiIntercept(pairIndex) = phiFit(end);
    etaExpected(pairIndex) = -ki^2 / 8;
    phiExpected(pairIndex) = -ki * omegaI / 8 * (1 + 2 * omegaJ / omegaI);
end

assert(max(abs(etaIntercept - etaExpected)) < 2e-8 && ...
    max(abs(phiIntercept - phiExpected)) < 2e-8, ...
    'janssen_diagonal_limit:kernelMismatch', ...
    'The B2/B3 continuous action limit does not recover the closed kernels.');

% Distinct j has two labelled placements in the B terms.  Their sum gives
% the cross terms used by the diagonal spectral reconstruction.  For j=i
% they merge into the single-wave Janssen A16 coefficient instead.
fprintf('PASS: Janssen diagonal action B2/B3 continuous limit\n');
for pairIndex = 1:nPair
    fprintf(['  {ki,kj}={%.3g,%.3g}: one-placement {eta,phiS}=', ...
        '{%+.10g,%+.10g}\n'], pairs(pairIndex, 1), pairs(pairIndex, 2), ...
        etaIntercept(pairIndex), phiIntercept(pairIndex));
end

results = table(pairs(:, 1), pairs(:, 2), etaIntercept, etaExpected, ...
    phiIntercept, phiExpected, 'VariableNames', {'ki', 'kj', ...
    'eta_one_placement', 'eta_expected', 'phiS_one_placement', ...
    'phiS_expected'});
writetable(results, fullfile(scriptDir, ...
    'janssen_deepwater_diagonal_action_limit.csv'));
