function regression_ow3d_deepwater_pair_kernel_plan_1d
%REGRESSION_OW3D_DEEPWATER_PAIR_KERNEL_PLAN_1D Exact-grid plan regression.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(fileparts(scriptDir));
run(fullfile(matlabDir, 'setup_paths.m'));

g = 9.81;
Lx = 2400;
Nx = 256;
dk = 2*pi/Lx;
mode = [17; 21; 28; 36];
k = mode.*dk;
c = [0.73+0.11i; 0.51-0.18i; 0.34+0.09i; 0.21-0.07i];

plan = ow3d_build_deepwater_pair_kernel_plan_1d(k, dk, g);
planned = ow3d_apply_deepwater_pair_kernel_plan_1d(plan, c);
assert(plan.maxPositiveTargetMode < Nx/2, ...
    'ow3d_pair_regression:aliasing', ...
    'Increase Nx so every planned target remains below Nyquist.');

coeffs = struct('a', real(c), 'b', imag(c), 'kx', k, ...
    'ky', zeros(size(k)), 'g', g);
[eta3, phiS3] = ...
    janssen_deepwater_canonical_t0_ordered_triples_spectral_1d( ...
    coeffs, Lx, Nx);
etaAmplitude = 2.*fft(eta3(:))./Nx;
phiAmplitude = 2.*fft(phiS3(:))./Nx;
target = (1:plan.maxPositiveTargetMode).'+1;
etaReference = etaAmplitude(target);
phiReference = phiAmplitude(target);

etaRelative = norm(planned.eta3-etaReference)./max(norm(etaReference),eps);
phiRelative = norm(planned.phiS3-phiReference)./max(norm(phiReference),eps);
etaAbsolute = max(abs(planned.eta3-etaReference));
phiAbsolute = max(abs(planned.phiS3-phiReference));
assert(max([etaRelative, phiRelative]) < 2e-13, ...
    'ow3d_pair_regression:mismatch', ...
    'Cached contraction does not match direct spectral reconstruction.');

fprintf('PASS: deep-water eta/phiS pair kernel plan regression\n');
fprintf('  eta relative %.3e, max absolute %.3e\n', ...
    etaRelative, etaAbsolute);
fprintf('  phi relative %.3e, max absolute %.3e\n', ...
    phiRelative, phiAbsolute);
fprintf('  retained ordered triples %d; omitted K=0 %d\n', ...
    plan.retainedOrderedTripleCount, plan.omittedZeroCount);
end
