% Finite-depth MF12 residual against the physical Euler surface equations.
%
% Gate A is a single wave with the Janssen A13 nonlinear frequency and
% tests the complete nonzero Fourier field.  Gate B is a three-atom field
% evolved linearly in canonical coordinates; because the finite-depth
% cross-action Zakharov frequency shift is not yet an independent
% primitive, primary carrier bins are projected out in Gate B.  All
% remaining nonprimary residual is then tested in two distinct ways.
% For one atom it must be O(lambda^4).  For several atoms an initially
% zero target-free coordinate may still have a nonzero O(lambda^3) time
% derivative.  The leading residual must therefore lie in the linear
% free-wave polarization subspace, while the polarization mismatch is
% required to be O(lambda^4).  This tests the available evolution degree
% of freedom without adding any extra instantaneous t=0 coordinate.

scriptDirectory = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(scriptDirectory);
run(fullfile(matlabDirectory, 'setup_paths.m'));

g = 9.81;
kp = 1;
kpDepth = [0.6, 1, 2, 5];
amplitudeScales = [1, 0.5, 0.25, 0.125];
baseAmplitude = 0.04;
Lx = 40 .* pi;
Ly = 2 .* pi;
Nx = 2048;
Ny = 1;
dt = 2e-5;

threeK = [0.75, 1, 1.4];
threeWeights = [0.25, 0.45, 0.30];
threePhases = [0.2, -0.35, 0.7];
rowCount = numel(kpDepth) .* numel(amplitudeScales) .* 3;
caseColumn = strings(rowCount, 1);
depthColumn = zeros(rowCount, 1);
scaleColumn = zeros(rowCount, 1);
etaResidualColumn = zeros(rowCount, 1);
psiResidualColumn = zeros(rowCount, 1);
etaResidualOverCubic = zeros(rowCount, 1);
psiResidualOverCubic = zeros(rowCount, 1);
freePolarizationMismatch = nan(rowCount, 1);
freePolarizationRelativeMismatch = nan(rowCount, 1);

row = 0;
for depthIndex = 1:numel(kpDepth)
    h = kpDepth(depthIndex) ./ kp;
    for scaleIndex = 1:numel(amplitudeScales)
        lambda = amplitudeScales(scaleIndex);

        % Gate A: single finite-depth Stokes/Janssen branch.  Its nonlinear
        % carrier frequency is available independently from A13.
        cSingle = lambda .* baseAmplitude .* exp(1i .* 0.31);
        single = janssen_finite_depth_single_wave_action_1d(kp, g, h);
        omegaSingle = single.omega ...
            + single.nonlinearFrequency .* abs(cSingle) .^ 2;
        [etaSingle, psiSingle] = reconstruct_at_time( ...
            kp, cSingle, omegaSingle, h, kp, 0, ...
            Lx, Ly, Nx, Ny, g);
        % The composite wrapper intentionally owns no K=0 mass mode, while
        % the A13--A17 finite-depth Stokes convention has a nonzero mean
        % set-down.  Restore that independently prescribed O(a^2) datum
        % before testing the physical Euler equations.
        etaSingle = etaSingle ...
            + single.meanSetdown .* abs(cSingle) .^ 2;
        [etaSingleT, psiSingleT] = five_point_time_derivative( ...
            kp, cSingle, omegaSingle, h, kp, dt, ...
            Lx, Ly, Nx, Ny, g);
        [etaEuler, psiEuler] = finite_depth_euler_rhs_cubic_1d( ...
            etaSingle, psiSingle, Lx, g, h);
        etaResidual = remove_modes(etaSingleT - etaEuler, Lx, 0);
        psiResidual = remove_modes(psiSingleT - psiEuler, Lx, 0);
        row = row + 1;
        [caseColumn(row), depthColumn(row), scaleColumn(row), ...
            etaResidualColumn(row), psiResidualColumn(row), ...
            etaResidualOverCubic(row), psiResidualOverCubic(row)] = ...
            residual_row("single_full", kpDepth(depthIndex), lambda, ...
            etaResidual, psiResidual);

        etaResidual = remove_modes( ...
            etaSingleT - etaEuler, Lx, [0, kp]);
        psiResidual = remove_modes( ...
            psiSingleT - psiEuler, Lx, [0, kp]);
        row = row + 1;
        [caseColumn(row), depthColumn(row), scaleColumn(row), ...
            etaResidualColumn(row), psiResidualColumn(row), ...
            etaResidualOverCubic(row), psiResidualOverCubic(row)] = ...
            residual_row("single_nonprimary", ...
            kpDepth(depthIndex), lambda, etaResidual, psiResidual);

        % Gate B: non-arithmetic three-tone spectrum.  Project only zero
        % and primary carrier bins; every generated forced/bound target is
        % retained in the residual norm.
        cThree = lambda .* baseAmplitude .* threeWeights .* ...
            exp(1i .* threePhases);
        omegaThree = sqrt(g .* threeK .* tanh(h .* threeK));
        [etaThree, psiThree] = reconstruct_at_time( ...
            threeK, cThree, omegaThree, h, kp, 0, ...
            Lx, Ly, Nx, Ny, g);
        selfMean = 0;
        for componentIndex = 1:numel(threeK)
            component = janssen_finite_depth_single_wave_action_1d( ...
                threeK(componentIndex), g, h);
            selfMean = selfMean + component.meanSetdown .* ...
                abs(cThree(componentIndex)) .^ 2;
        end
        etaThree = etaThree + selfMean;
        [etaThreeT, psiThreeT] = five_point_time_derivative( ...
            threeK, cThree, omegaThree, h, kp, dt, ...
            Lx, Ly, Nx, Ny, g);
        [etaEuler, psiEuler] = finite_depth_euler_rhs_cubic_1d( ...
            etaThree, psiThree, Lx, g, h);
        etaResidualRaw = etaThreeT - etaEuler;
        psiResidualRaw = psiThreeT - psiEuler;
        [polarizationMismatch, polarizationRelative] = ...
            free_evolution_polarization_error( ...
            etaResidualRaw, psiResidualRaw, Lx, g, h, [0, threeK]);
        etaResidual = remove_modes( ...
            etaResidualRaw, Lx, [0, threeK]);
        psiResidual = remove_modes( ...
            psiResidualRaw, Lx, [0, threeK]);
        row = row + 1;
        [caseColumn(row), depthColumn(row), scaleColumn(row), ...
            etaResidualColumn(row), psiResidualColumn(row), ...
            etaResidualOverCubic(row), psiResidualOverCubic(row)] = ...
            residual_row("three_atom_nonprimary", ...
            kpDepth(depthIndex), lambda, etaResidual, psiResidual);
        freePolarizationMismatch(row) = polarizationMismatch;
        freePolarizationRelativeMismatch(row) = polarizationRelative;
    end
end

results = table(caseColumn, depthColumn, scaleColumn, ...
    etaResidualColumn, psiResidualColumn, ...
    etaResidualOverCubic, psiResidualOverCubic, ...
    freePolarizationMismatch, freePolarizationRelativeMismatch, ...
    'VariableNames', {'case_name', 'kp_d', 'amplitude_scale', ...
    'eta_residual_rms', 'phiS_residual_rms', ...
    'eta_residual_over_scale_cubed', ...
    'phiS_residual_over_scale_cubed', ...
    'free_polarization_mismatch', ...
    'free_polarization_relative_mismatch'});

slopes = build_slopes(results, kpDepth);
csvPath = fullfile(scriptDirectory, ...
    'finite_depth_mf12_euler_residual_order_1d.csv');
slopePath = fullfile(scriptDirectory, ...
    'finite_depth_mf12_euler_residual_order_1d_slopes.csv');
writetable(results, csvPath);
writetable(slopes, slopePath);
figurePath = fullfile(scriptDirectory, ...
    'finite_depth_mf12_euler_residual_order_1d.png');
plot_residual_summary(results, kpDepth, figurePath);
run_regression_gates(slopes, results, kpDepth);
disp(results);
disp(slopes);
fprintf('Wrote %s\n', csvPath);
fprintf('Wrote %s\n', slopePath);
fprintf('Wrote %s\n', figurePath);

function [eta, psi] = reconstruct_at_time( ...
    k, c0, omega, h, kp, time, Lx, Ly, Nx, Ny, g)
c = c0 .* exp(-1i .* omega .* time);
coeffs = struct('g', g, 'h', h, ...
    'a', real(c), 'b', imag(c), ...
    'kx', k, 'ky', zeros(size(k)), 'Ux', 0, 'Uy', 0);
[eta, psi] = mf12_canonical_t0_surface_fd_atoms_1d( ...
    coeffs, kp, Lx, Ly, Nx, Ny);
eta = reshape(eta, 1, []);
psi = reshape(psi, 1, []);
end

function [etaT, psiT] = five_point_time_derivative( ...
    k, c0, omega, h, kp, dt, Lx, Ly, Nx, Ny, g)
[etaM2, psiM2] = reconstruct_at_time( ...
    k, c0, omega, h, kp, -2 .* dt, Lx, Ly, Nx, Ny, g);
[etaM1, psiM1] = reconstruct_at_time( ...
    k, c0, omega, h, kp, -dt, Lx, Ly, Nx, Ny, g);
[etaP1, psiP1] = reconstruct_at_time( ...
    k, c0, omega, h, kp, dt, Lx, Ly, Nx, Ny, g);
[etaP2, psiP2] = reconstruct_at_time( ...
    k, c0, omega, h, kp, 2 .* dt, Lx, Ly, Nx, Ny, g);
etaT = (etaM2 - 8 .* etaM1 + 8 .* etaP1 - etaP2) ./ (12 .* dt);
psiT = (psiM2 - 8 .* psiM1 + 8 .* psiP1 - psiP2) ./ (12 .* dt);
end

function field = remove_modes(field, Lx, removedWavenumbers)
N = numel(field);
dk = 2 .* pi ./ Lx;
spectrum = fft(field);
for value = reshape(removedWavenumbers, 1, [])
    positiveIndex = mod(round(value ./ dk), N) + 1;
    negativeIndex = mod(round(-value ./ dk), N) + 1;
    spectrum([positiveIndex, negativeIndex]) = 0;
end
field = real(ifft(spectrum));
end

function [mismatch, relativeMismatch] = ...
    free_evolution_polarization_error( ...
    etaResidual, psiResidual, Lx, g, h, removedWavenumbers)
N = numel(etaResidual);
dk = 2 .* pi ./ Lx;
k = (0:(N / 2)) .* dk;
etaSpectrum = fft(etaResidual) ./ N;
psiSpectrum = fft(psiResidual) ./ N;
etaSpectrum = etaSpectrum(1:(N / 2 + 1));
psiSpectrum = psiSpectrum(1:(N / 2 + 1));
keep = k > 0;
for value = reshape(removedWavenumbers, 1, [])
    keep = keep & abs(k - abs(value)) > 0.25 .* dk;
end
omega = sqrt(g .* k(keep) .* tanh(h .* k(keep)));
mu = -omega ./ (k(keep) .* tanh(h .* k(keep)));
expectedPsiResidual = 1i .* mu .* etaSpectrum(keep);
difference = psiSpectrum(keep) - expectedPsiResidual;
mismatch = sqrt(sum(abs(difference) .^ 2));
scale = sqrt(sum(abs(psiSpectrum(keep)) .^ 2) ...
    + sum(abs(expectedPsiResidual) .^ 2));
relativeMismatch = mismatch ./ max(scale, eps);
end

function [name, depth, scale, etaNorm, psiNorm, ...
    etaOverCubic, psiOverCubic] = ...
    residual_row(name, depth, scale, etaResidual, psiResidual)
etaNorm = sqrt(mean(abs(etaResidual) .^ 2));
psiNorm = sqrt(mean(abs(psiResidual) .^ 2));
etaOverCubic = etaNorm ./ scale .^ 3;
psiOverCubic = psiNorm ./ scale .^ 3;
end

function slopes = build_slopes(results, kpDepth)
caseNames = unique(results.case_name, 'stable');
row = 0;
caseColumn = strings(numel(caseNames) .* numel(kpDepth), 1);
depthColumn = zeros(size(caseColumn));
etaSlope = zeros(size(caseColumn));
psiSlope = zeros(size(caseColumn));
polarizationMismatchSlope = nan(size(caseColumn));
for caseIndex = 1:numel(caseNames)
    for depthIndex = 1:numel(kpDepth)
        row = row + 1;
        mask = results.case_name == caseNames(caseIndex) & ...
            results.kp_d == kpDepth(depthIndex);
        x = log(results.amplitude_scale(mask));
        etaFit = polyfit(x, log(results.eta_residual_rms(mask)), 1);
        psiFit = polyfit(x, log(results.phiS_residual_rms(mask)), 1);
        caseColumn(row) = caseNames(caseIndex);
        depthColumn(row) = kpDepth(depthIndex);
        etaSlope(row) = etaFit(1);
        psiSlope(row) = psiFit(1);
        mismatchValues = results.free_polarization_mismatch(mask);
        finiteMismatch = isfinite(mismatchValues) & mismatchValues > 0;
        if nnz(finiteMismatch) >= 2
            mismatchFit = polyfit( ...
                x(finiteMismatch), log(mismatchValues(finiteMismatch)), 1);
            polarizationMismatchSlope(row) = mismatchFit(1);
        end
    end
end
slopes = table(caseColumn, depthColumn, etaSlope, psiSlope, ...
    polarizationMismatchSlope, ...
    'VariableNames', {'case_name', 'kp_d', ...
    'eta_residual_power', 'phiS_residual_power', ...
    'free_polarization_mismatch_power'});
end

function run_regression_gates(slopes, results, kpDepth)
singleMask = slopes.case_name == "single_nonprimary";
assert(all(slopes.eta_residual_power(singleMask) > 3.85), ...
    'Single-wave eta nonprimary residual failed the O(lambda^4) gate.');
assert(all(slopes.phiS_residual_power(singleMask) > 3.85), ...
    'Single-wave phiS nonprimary residual failed the O(lambda^4) gate.');

threeMask = slopes.case_name == "three_atom_nonprimary";
assert(all(slopes.eta_residual_power(threeMask) > 2.8 & ...
    slopes.eta_residual_power(threeMask) < 3.35), ...
    'Three-wave eta residual is not an O(lambda^3) target-free velocity.');
assert(all(slopes.phiS_residual_power(threeMask) > 2.8 & ...
    slopes.phiS_residual_power(threeMask) < 3.35), ...
    'Three-wave phiS residual is not an O(lambda^3) target-free velocity.');
assert(all(slopes.free_polarization_mismatch_power(threeMask) > 3.85), ...
    'Target-free polarization mismatch failed the O(lambda^4) gate.');

for depthIndex = 1:numel(kpDepth)
    mask = results.case_name == "three_atom_nonprimary" & ...
        results.kp_d == kpDepth(depthIndex);
    subset = sortrows(results(mask, :), 'amplitude_scale', 'descend');
    assert(all(diff(subset.free_polarization_relative_mismatch) < 0), ...
        'Relative target-free polarization mismatch is not monotone.');
    assert(subset.free_polarization_relative_mismatch(end) < 0.06, ...
        'Small-amplitude target-free polarization mismatch is too large.');
end
end

function plot_residual_summary(results, kpDepth, figurePath)
colors = lines(numel(kpDepth));
figureHandle = figure('Color', 'w', 'Position', [100, 100, 1100, 430]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
hold on;
for depthIndex = 1:numel(kpDepth)
    mask = results.case_name == "three_atom_nonprimary" & ...
        results.kp_d == kpDepth(depthIndex);
    subset = sortrows(results(mask, :), 'amplitude_scale');
    loglog(subset.amplitude_scale, subset.phiS_residual_rms, '-o', ...
        'Color', colors(depthIndex, :), 'LineWidth', 1.4, ...
        'DisplayName', sprintf('k_p d = %.1f', kpDepth(depthIndex)));
end
grid on;
xlabel('amplitude scale \lambda');
ylabel('three-atom nonprimary residual RMS');
title('O(\lambda^3) residual: target-free initial velocity');
legend('Location', 'northwest');

nexttile;
hold on;
for depthIndex = 1:numel(kpDepth)
    mask = results.case_name == "three_atom_nonprimary" & ...
        results.kp_d == kpDepth(depthIndex);
    subset = sortrows(results(mask, :), 'amplitude_scale');
    loglog(subset.amplitude_scale, ...
        subset.free_polarization_relative_mismatch, '-o', ...
        'Color', colors(depthIndex, :), 'LineWidth', 1.4, ...
        'DisplayName', sprintf('k_p d = %.1f', kpDepth(depthIndex)));
end
grid on;
xlabel('amplitude scale \lambda');
ylabel('relative free-polarization mismatch');
title('Relative mismatch O(\lambda): absolute mismatch O(\lambda^4)');
legend('Location', 'northwest');

exportgraphics(figureHandle, figurePath, 'Resolution', 180);
close(figureHandle);
end
