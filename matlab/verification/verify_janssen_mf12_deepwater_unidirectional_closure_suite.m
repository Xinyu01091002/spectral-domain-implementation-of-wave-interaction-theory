% Small deep-water, unidirectional closure suite for non-symmetric spectra
% and nonzero primary phases.  Each case compares strict-cubic mapped MF12
% odd fields with Janssen diagonal action plus non-diagonal R.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));
creamerRoot = 'C:\Research\Some Creamer\MATLAB';
addpath(fullfile(creamerRoot, 'core'));
addpath(fullfile(creamerRoot, 'unidirectional'));

g = 1;
h = 100;
Lx = 80 * pi;
Ly = 2 * pi;
Nx = 1024;
Ny = 1;
cases = {
    struct('name', "one-active-label", 'k', [1.0, 1.3], ...
        'a', [0.030, 0], 'b', [0.009, 0]), ...
    struct('name', "two-phase", 'k', [0.8, 1.3], ...
        'a', [0.030, 0.021], 'b', [0.009, -0.006]), ...
    struct('name', "three-asymmetric", 'k', [0.7, 1.05, 1.6], ...
        'a', [0.027, 0.018, 0.013], 'b', [-0.008, 0.006, 0.004]), ...
    struct('name', "four-phase", 'k', [0.65, 0.9, 1.25, 1.7], ...
        'a', [0.023, 0.019, 0.015, 0.010], ...
        'b', [0.007, -0.005, 0.004, -0.003]) ...
    };

high = 1/4;
low = 1/8;
nCase = numel(cases);
etaResidual = zeros(nCase, 1);
phiResidual = zeros(nCase, 1);
etaResidualK = zeros(nCase, 1);
phiResidualK = zeros(nCase, 1);

for caseIndex = 1:nCase
    cfg = cases{caseIndex};
    c = cfg.a + 1i .* cfg.b;
    [etaHigh, phiHigh] = mapped_mf12_odd( ...
        high .* c, cfg.k, g, h, Lx, Ly, Nx, Ny);
    [etaLow, phiLow] = mapped_mf12_odd( ...
        low .* c, cfg.k, g, h, Lx, Ly, Nx, Ny);
    etaMF12 = (32 .* etaLow - etaHigh) ./ (3 .* high^3);
    phiMF12 = (32 .* phiLow - phiHigh) ./ (3 .* high^3);

    coeffs = mf12_direct_coefficients(3, g, h, real(c), imag(c), ...
        cfg.k, zeros(size(cfg.k)), 0, 0);
    [etaR, phiR] = janssen_deepwater_regular_subharmonic_spectral_1d( ...
        coeffs, Lx, Nx, 0);
    [etaD, phiD] = janssen_deepwater_diagonal_action_spectral_1d( ...
        coeffs, Lx, Nx);
    etaJanssen = reshape(etaR, 1, []) + reshape(etaD, 1, []);
    phiJanssen = reshape(phiR, 1, []) + reshape(phiD, 1, []);
    etaResidual(caseIndex) = max(abs(etaMF12 - etaJanssen));
    phiResidual(caseIndex) = max(abs(phiMF12 - phiJanssen));
    etaResidualHat = fft(etaMF12 - etaJanssen) / Nx;
    phiResidualHat = fft(phiMF12 - phiJanssen) / Nx;
    [~, etaIndex] = max(abs(etaResidualHat));
    [~, phiIndex] = max(abs(phiResidualHat));
    mode = [0:(Nx / 2), (-Nx / 2 + 1):-1];
    etaResidualK(caseIndex) = 2 * pi * mode(etaIndex) / Lx;
    phiResidualK(caseIndex) = 2 * pi * mode(phiIndex) / Lx;
end

assert(max(etaResidual) < 5e-9 && max(phiResidual) < 5e-9, ...
    'janssen_mf12_suite:closureFailure', ...
    'A phase-rich deep-water closure case failed.');

results = table(string(cellfun(@(s) s.name, cases, 'UniformOutput', false)).', ...
    etaResidual, etaResidualK, phiResidual, phiResidualK, ...
    'VariableNames', {'case_name', 'max_eta_residual', 'eta_residual_k', ...
    'max_phiS_residual', 'phiS_residual_k'});
writetable(results, fullfile(scriptDir, ...
    'janssen_mf12_deepwater_unidirectional_closure_suite.csv'));
fprintf('PASS: phase-rich deep-water Janssen/MF12 closure suite\n');
disp(results);

function [etaOdd, phiOdd] = mapped_mf12_odd(c, kx, g, h, Lx, Ly, Nx, Ny)
phaseList = (0:7) * pi / 4;
etaHatPhase = complex(zeros(numel(phaseList), Nx));
phiHatPhase = complex(zeros(numel(phaseList), Nx));
for phaseIndex = 1:numel(phaseList)
    cPhase = c .* exp(1i .* phaseList(phaseIndex));
    coeffs = mf12_direct_coefficients(3, g, h, real(cPhase), imag(cPhase), ...
        kx, zeros(size(kx)), 0, 0);
    coeffs = mf12_set_target_free_modes(coeffs, []);
    [eta, phiS, X] = ...
        mf12_canonical_t0_surface_deepwater_1d( ...
        coeffs, Lx, Ly, Nx, Ny);
    etaHatPhase(phaseIndex, :) = fft(eta) / Nx;
    phiHatPhase(phaseIndex, :) = fft(phiS) / Nx;
end
phaseWeight = exp(-1i .* phaseList(:));
etaPlus = (phaseWeight.' * etaHatPhase) ./ numel(phaseList);
etaMinus = (conj(phaseWeight).' * etaHatPhase) ./ numel(phaseList);
phiPlus = (phaseWeight.' * phiHatPhase) ./ numel(phaseList);
phiMinus = (conj(phaseWeight).' * phiHatPhase) ./ numel(phaseList);
etaPhaseOne = real(ifft((etaPlus + etaMinus) .* Nx));
phiPhaseOne = real(ifft((phiPlus + phiMinus) .* Nx));
x = X(1, :);
etaLinear = real(sum(c(:) .* exp(1i .* kx(:) * x), 1));
phiLinear = linear_surface_potential(etaLinear, x, g);
etaOdd = etaPhaseOne - etaLinear;
phiOdd = phiPhaseOne - phiLinear;
end

function phi = linear_surface_potential(eta, x, g)
N = numel(eta);
dx = mean(diff(x));
L = N * dx;
mode = [0:(N / 2), (-N / 2 + 1):-1];
k = (2 * pi / L) * mode;
etaHat = fft(eta) / N;
phiHat = zeros(size(etaHat));
phiHat(k > 0) = -1i * sqrt(g ./ k(k > 0)) .* etaHat(k > 0);
phiHat(k < 0) = 1i * sqrt(g ./ abs(k(k < 0))) .* etaHat(k < 0);
phi = real(ifft(phiHat * N));
end
