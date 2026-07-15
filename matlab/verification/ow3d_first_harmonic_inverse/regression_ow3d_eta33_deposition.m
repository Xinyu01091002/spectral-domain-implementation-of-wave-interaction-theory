% Independent eta33 reconstruction gate. At t=0, the difference between
% full MF12 order-3 and order-2 surfaces must equal direct deposition of the
% retained third-superharmonic branches on the native OW3D grid.

here = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(fileparts(here));
run(fullfile(matlabDirectory,'setup_paths.m'));
caseDir = fullfile(here,'outputs', ...
    'energy9999_alpha8_akp012_kd5_step01200');
primary = readtable(fullfile(caseDir, ...
    'eta33_primary_coordinate_spectra.csv'));
summary = readtable(fullfile(caseDir,'phase_gate_summary.csv'));
waveforms = readtable(fullfile(caseDir,'eta33_c31_waveforms.csv'));
c = primary.rawEta1Real+1i*primary.rawEta1Imag;
k = primary.k;
args = {9.81,summary.h(1),real(c),imag(c),k,zeros(size(k)),0,0, ...
    struct('enable_subharmonic',false)};
coeffs2 = mf12_spectral_coefficients(2,args{:});
coeffs3 = mf12_spectral_coefficients(3,args{:});
[eta2,~,~,~] = mf12_spectral_surface(coeffs2, ...
    summary.Lx(1),1,summary.fftNx(1),1,0);
[eta3,~,~,~] = mf12_spectral_surface(coeffs3, ...
    summary.Lx(1),1,summary.fftNx(1),1,0);
surfaceDifference = eta3(:)-eta2(:);
relativeL2 = norm(surfaceDifference- ...
    waveforms.mf12Eta33RawUnfiltered_m)/ ...
    norm(waveforms.mf12Eta33RawUnfiltered_m);
assert(relativeL2<1e-11,'ow3d_eta33:regression', ...
    'Direct eta33 deposition disagrees with order3-order2 surface.');
result = table(relativeL2,1e-11,summary.Akp(1),summary.step(1), ...
    'VariableNames', {'relativeL2','tolerance','Akp','step'});
outputDir = fullfile(here,'outputs','eta33_c31_summary');
writetable(result,fullfile(outputDir, ...
    'eta33_deposition_regression.csv'));
disp(result);
