function regression_ow3d_mf12_superharmonic_pair_1d
%REGRESSION_OW3D_MF12_SUPERHARMONIC_PAIR_1D Pair predictor phase regression.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(fileparts(scriptDir));
run(fullfile(matlabDir,'setup_paths.m'));
addpath(scriptDir);

g = 9.81;
h = 180;
Lx = 2400;
Nx = 256;
dk = 2*pi/Lx;
mode = [11;14;18;23];
k = mode.*dk;
c = [0.72+0.13i;0.48-0.19i;0.31+0.08i;0.17-0.05i];
phase = (0:7).'.*pi/4;
etaError = zeros(2,1);
phiError = zeros(2,1);

for order = 2:3
    predicted = ow3d_predict_mf12_superharmonic_pair_1d( ...
        c,k,g,h,Nx,dk,order);
    etaHat = complex(zeros(numel(phase),Nx));
    phiHat = complex(zeros(numel(phase),Nx));
    for q = 1:numel(phase)
        cp = c.*exp(1i.*phase(q));
        coeffs = mf12_spectral_coefficients(order,g,h,real(cp),imag(cp), ...
            k,zeros(size(k)),0,0,struct('enable_subharmonic',false));
        [eta,phiS] = mf12_spectral_surface(coeffs,Lx,2*pi,Nx,1,0);
        etaHat(q,:) = fft(eta)./Nx;
        phiHat(q,:) = fft(phiS)./Nx;
    end
    weight = exp(-1i.*order.*phase);
    etaPlus = (weight.'*etaHat)./numel(phase);
    etaMinus = (conj(weight).'*etaHat)./numel(phase);
    phiPlus = (weight.'*phiHat)./numel(phase);
    phiMinus = (conj(weight).'*phiHat)./numel(phase);
    etaExtracted = real(ifft((etaPlus+etaMinus).*Nx));
    phiExtracted = real(ifft((phiPlus+phiMinus).*Nx));
    etaError(order-1) = norm(predicted.eta(:)-etaExtracted(:))./...
        max(norm(etaExtracted),eps);
    phiError(order-1) = norm(predicted.phiS(:)-phiExtracted(:))./...
        max(norm(phiExtracted),eps);
end
assert(max([etaError;phiError]) < 2e-11, ...
    'ow3d_super_pair_regression:mismatch', ...
    'The eta/phiS superharmonic predictor failed phase extraction.');
fprintf('PASS: MF12 eta/phiS superharmonic pair predictor regression\n');
fprintf('  order 2 relative errors eta %.3e phiS %.3e\n', ...
    etaError(1),phiError(1));
fprintf('  order 3 relative errors eta %.3e phiS %.3e\n', ...
    etaError(2),phiError(2));
end
