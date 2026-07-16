% Strict-cubic gate: complete Janssen diagonal action plus R must equal the
% mapped-MF12 canonical odd field after removing O(a^5) remnants by a
% two-amplitude Richardson extraction.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));
creamerRoot = 'C:\Research\Some Creamer\MATLAB';
addpath(fullfile(creamerRoot, 'core'));
addpath(fullfile(creamerRoot, 'unidirectional'));

g = 9.81;
kp = 0.0279;
h = 100 / kp;
kwLeft = 0.004606;
alphaEnvelope = 8;
kwRight = sqrt(kp^2 / (2 * log(10^alphaEnvelope)));
Akp = 0.12;
Afocus = Akp / kp;
Lx = 4000;
Ly = 100;
Nx = 2048;
Ny = 1;
dk = 2 * pi / Lx;
kIndex = ceil((kp - 4 * kwLeft) / dk):floor((kp + 4 * kwRight) / dk);
kx = kIndex * dk;
width = kwRight * ones(size(kx));
width(kx < kp) = kwLeft;
shape = exp(-(kx - kp).^2 ./ (2 * width.^2));
keep = shape >= 1e-3;
kx = kx(keep);
shape = shape(keep);
a = Afocus * shape * dk / sum(shape * dk);
assert(numel(a) == 22, 'Expected the established 22-mode spectrum.');

high = 1/4;
low = 1/8;
[etaHigh, phiHigh, x] = mapped_mf12_odd(a * high, kx, g, h, Lx, Ly, Nx, Ny);
[etaLow, phiLow] = mapped_mf12_odd(a * low, kx, g, h, Lx, Ly, Nx, Ny);
etaMF12Cubic = (32 * etaLow - etaHigh) / (3 * high^3);
phiMF12Cubic = (32 * phiLow - phiHigh) / (3 * high^3);

coeffs = mf12_direct_coefficients(3, g, h, a, zeros(size(a)), ...
    kx, zeros(size(kx)), 0, 0);
[etaR, phiR] = janssen_deepwater_regular_subharmonic_spectral_1d( ...
    coeffs, Lx, Nx, 0);
[etaD, phiD] = janssen_deepwater_diagonal_action_spectral_1d( ...
    coeffs, Lx, Nx);
etaJanssen = reshape(etaR, 1, []) + reshape(etaD, 1, []);
phiJanssen = reshape(phiR, 1, []) + reshape(phiD, 1, []);

etaResidual = max(abs(etaMF12Cubic - etaJanssen));
phiResidual = max(abs(phiMF12Cubic - phiJanssen));
assert(etaResidual < 5e-9 && phiResidual < 5e-9, ...
    'janssen_diagonal_gate:mf12Mismatch', ...
    'Strict-cubic Janssen diagonal+R does not match mapped MF12.');

fprintf('PASS: strict-cubic Janssen diagonal action plus R equals mapped MF12\n');
fprintf('  residuals {eta,phiS} = {%.3e, %.3e}\n', etaResidual, phiResidual);

results = table(etaResidual, phiResidual, ...
    'VariableNames', {'max_eta_residual_m', 'max_phiS_residual_m2ps'});
writetable(results, fullfile(scriptDir, ...
    'janssen_diagonal_action_mf12_cubic_gate.csv'));

function [etaOdd, phiOdd, x] = mapped_mf12_odd(a, kx, g, h, Lx, Ly, Nx, Ny)
phaseList = (0:7) * pi / 4;
etaHatPhase = complex(zeros(numel(phaseList), Nx));
phiHatPhase = complex(zeros(numel(phaseList), Nx));
for phaseIndex = 1:numel(phaseList)
    phase = phaseList(phaseIndex);
    coeffs = mf12_direct_coefficients(3, g, h, ...
        a * cos(phase), a * sin(phase), kx, zeros(size(kx)), 0, 0);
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
x = X(1, :);
etaLinear = sum(a(:) .* cos(kx(:) * x), 1);
phiLinear = linear_surface_potential(etaLinear, x, g);
etaOdd = real(ifft((etaPlus + etaMinus) .* Nx)) - etaLinear;
phiOdd = real(ifft((phiPlus + phiMinus) .* Nx)) - phiLinear;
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
