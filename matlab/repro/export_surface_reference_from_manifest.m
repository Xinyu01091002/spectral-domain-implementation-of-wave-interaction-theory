function export_surface_reference_from_manifest(caseDir)
%EXPORT_SURFACE_REFERENCE_FROM_MANIFEST Export MATLAB eta/phi for a shared case.
% This intentionally omits volume kinematics so a high-resolution
% cross-language free-surface verification remains targeted and inexpensive.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

manifestPath = fullfile(caseDir, 'case.json');
manifest = jsondecode(fileread(manifestPath));
inp = manifest.inputs;

a = readmatrix(fullfile(caseDir, manifest.arrays.a));
b = readmatrix(fullfile(caseDir, manifest.arrays.b));
kx = readmatrix(fullfile(caseDir, manifest.arrays.kx));
ky = readmatrix(fullfile(caseDir, manifest.arrays.ky));
coeffs = mf12_spectral_coefficients(inp.order, inp.g, inp.h, a(:).', b(:).', kx(:).', ky(:).', inp.Ux, inp.Uy, struct('enable_subharmonic', false));
coeffs.third_order_subharmonic_mode = inp.subharmonic_mode;
[eta, phi, X, Y] = mf12_spectral_surface(coeffs, inp.Lx, inp.Ly, inp.Nx, inp.Ny, inp.t);

refDir = fullfile(caseDir, 'reference', 'matlab_surface');
if ~exist(refDir, 'dir')
    mkdir(refDir);
end
writematrix(eta, fullfile(refDir, 'eta.csv'));
writematrix(phi, fullfile(refDir, 'phi.csv'));
writematrix(X(1,:).', fullfile(refDir, 'x.csv'));
writematrix(Y(:,1), fullfile(refDir, 'y.csv'));

manifest.reference = struct('arrays', struct( ...
    'eta', fullfile('reference', 'matlab_surface', 'eta.csv'), ...
    'phi', fullfile('reference', 'matlab_surface', 'phi.csv'), ...
    'x', fullfile('reference', 'matlab_surface', 'x.csv'), ...
    'y', fullfile('reference', 'matlab_surface', 'y.csv')));
manifest.tolerances = struct('eta_max_abs_err', 1e-6, 'eta_rms_err', 1e-7, 'eta_relative_l2_err', 1e-6, ...
    'phi_max_abs_err', 1e-6, 'phi_rms_err', 1e-7, 'phi_relative_l2_err', 1e-6);

fid = fopen(manifestPath, 'w');
cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%s', jsonencode(manifest, 'PrettyPrint', true));
end
