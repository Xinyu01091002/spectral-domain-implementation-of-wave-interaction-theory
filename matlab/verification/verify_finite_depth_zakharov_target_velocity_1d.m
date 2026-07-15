% Coefficient-level gate for finite-depth target-free initial velocities.
%
% The instantaneous completed-MF12 surface keeps every nonprimary target
% coordinate at zero.  This script computes its allowed initial velocity
% directly from the finite-depth Zakharov T kernel and compares each target
% coefficient with the velocity inferred independently from the physical
% Euler residual.  Adding the Hamiltonian velocity must reduce the complete
% nonprimary residual from O(lambda^3) to O(lambda^4).

scriptDirectory = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(scriptDirectory);
run(fullfile(matlabDirectory, 'setup_paths.m'));

g = 9.81;
kp = 1;
kpDepth = [0.6, 1, 2, 5];
amplitudeScales = [1, 0.5, 0.25, 0.125];
baseAmplitude = 0.04;
k = [0.75, 1, 1.4];
weights = [0.25, 0.45, 0.30];
phases = [0.2, -0.35, 0.7];
Lx = 40 .* pi;
Ly = 2 .* pi;
Nx = 2048;
Ny = 1;
dt = 2e-5;
x = (0:(Nx - 1)) .* (Lx ./ Nx);

rowCount = numel(kpDepth) .* numel(amplitudeScales);
depthColumn = zeros(rowCount, 1);
scaleColumn = zeros(rowCount, 1);
rawEtaRms = zeros(rowCount, 1);
rawPhiRms = zeros(rowCount, 1);
correctedEtaRms = zeros(rowCount, 1);
correctedPhiRms = zeros(rowCount, 1);
dotCAbsoluteMismatch = zeros(rowCount, 1);
dotCRelativeMismatch = zeros(rowCount, 1);
dotPsiAbsoluteMismatch = zeros(rowCount, 1);
dotPsiRelativeMismatch = zeros(rowCount, 1);

row = 0;
for depthIndex = 1:numel(kpDepth)
    h = kpDepth(depthIndex) ./ kp;
    omega = janssen_finite_depth_omega_1d(k, g, h);
    for scaleIndex = 1:numel(amplitudeScales)
        row = row + 1;
        lambda = amplitudeScales(scaleIndex);
        depthColumn(row) = kpDepth(depthIndex);
        scaleColumn(row) = lambda;
        c = lambda .* baseAmplitude .* weights .* exp(1i .* phases);
        coeffs = make_coefficients(k, c, g, h);
        [eta, psi] = reconstruct_at_time( ...
            k, c, omega, h, kp, 0, Lx, Ly, Nx, Ny, g);
        eta = eta + self_mean(coeffs);
        [etaT, psiT] = five_point_time_derivative( ...
            k, c, omega, h, kp, dt, Lx, Ly, Nx, Ny, g);
        [etaEuler, psiEuler] = finite_depth_euler_rhs_cubic_1d( ...
            eta, psi, Lx, g, h);
        etaResidual = etaT - etaEuler;
        psiResidual = psiT - psiEuler;

        velocity = janssen_fd_target_free_velocity_coefficients_1d( ...
            coeffs, kp);
        etaVelocityField = coefficient_field( ...
            velocity.kx, velocity.dotEtaCoefficient, x);
        psiVelocityField = coefficient_field( ...
            velocity.kx, velocity.dotPhiSCoefficient, x);
        etaCorrected = etaResidual + etaVelocityField;
        psiCorrected = psiResidual + psiVelocityField;

        etaRawNonprimary = remove_modes(etaResidual, Lx, [0, k]);
        psiRawNonprimary = remove_modes(psiResidual, Lx, [0, k]);
        etaCorrectedNonprimary = remove_modes(etaCorrected, Lx, [0, k]);
        psiCorrectedNonprimary = remove_modes(psiCorrected, Lx, [0, k]);
        rawEtaRms(row) = rms(etaRawNonprimary);
        rawPhiRms(row) = rms(psiRawNonprimary);
        correctedEtaRms(row) = rms(etaCorrectedNonprimary);
        correctedPhiRms(row) = rms(psiCorrectedNonprimary);

        inferredDotC = -field_coefficients_at_targets( ...
            etaResidual, velocity.kx, Lx);
        inferredDotPsi = -field_coefficients_at_targets( ...
            psiResidual, velocity.kx, Lx);
        dotCDifference = inferredDotC - velocity.dotC;
        dotPsiDifference = inferredDotPsi ...
            - velocity.dotPhiSCoefficient;
        dotCAbsoluteMismatch(row) = rms(abs(dotCDifference));
        dotCRelativeMismatch(row) = norm(dotCDifference) ./ ...
            max(norm(inferredDotC) + norm(velocity.dotC), eps);
        dotPsiAbsoluteMismatch(row) = rms(abs(dotPsiDifference));
        dotPsiRelativeMismatch(row) = norm(dotPsiDifference) ./ ...
            max(norm(inferredDotPsi) ...
            + norm(velocity.dotPhiSCoefficient), eps);
    end
end

results = table(depthColumn, scaleColumn, rawEtaRms, rawPhiRms, ...
    correctedEtaRms, correctedPhiRms, dotCAbsoluteMismatch, ...
    dotCRelativeMismatch, dotPsiAbsoluteMismatch, ...
    dotPsiRelativeMismatch, ...
    'VariableNames', {'kp_d', 'amplitude_scale', ...
    'raw_eta_nonprimary_rms', 'raw_phiS_nonprimary_rms', ...
    'corrected_eta_nonprimary_rms', ...
    'corrected_phiS_nonprimary_rms', ...
    'dotC_absolute_mismatch', 'dotC_relative_mismatch', ...
    'dotPhiS_absolute_mismatch', 'dotPhiS_relative_mismatch'});
slopes = fit_slopes(results, kpDepth);

for depthIndex = 1:numel(kpDepth)
    mask = results.kp_d == kpDepth(depthIndex);
    assert(all(diff(results.dotC_relative_mismatch(mask)) < 0) && ...
        all(diff(results.dotPhiS_relative_mismatch(mask)) < 0), ...
        'finite_depth_target_velocity:relativeConvergence', ...
        'The coefficient mismatch does not decrease with amplitude.');
end
assert(all(slopes.dotC_mismatch_power > 3.85) && ...
    all(slopes.dotPhiS_mismatch_power > 3.85), ...
    'finite_depth_target_velocity:coefficientOrder', ...
    'Hamiltonian and Euler target velocities do not agree through cubic order.');
assert(all(slopes.corrected_eta_power > 3.85) && ...
    all(slopes.corrected_phiS_power > 3.85), ...
    'finite_depth_target_velocity:fieldOrder', ...
    'The Hamiltonian target velocity did not close the nonprimary field.');

csvPath = fullfile(scriptDirectory, ...
    'finite_depth_zakharov_target_velocity_1d.csv');
slopePath = fullfile(scriptDirectory, ...
    'finite_depth_zakharov_target_velocity_1d_slopes.csv');
pngPath = fullfile(scriptDirectory, ...
    'finite_depth_zakharov_target_velocity_1d.png');
writetable(results, csvPath);
writetable(slopes, slopePath);
plot_results(results, kpDepth, pngPath);
disp(results);
disp(slopes);
fprintf('Wrote %s\n', csvPath);
fprintf('Wrote %s\n', slopePath);
fprintf('Wrote %s\n', pngPath);

function coeffs = make_coefficients(k, c, g, h)
coeffs = struct('g', g, 'h', h, 'a', real(c), 'b', imag(c), ...
    'kx', k, 'ky', zeros(size(k)), 'Ux', 0, 'Uy', 0);
end

function value = self_mean(coeffs)
c = coeffs.a + 1i .* coeffs.b;
value = 0;
for index = 1:numel(c)
    atom = janssen_finite_depth_single_wave_action_1d( ...
        coeffs.kx(index), coeffs.g, coeffs.h);
    value = value + atom.meanSetdown .* abs(c(index)) .^ 2;
end
end

function [eta, psi] = reconstruct_at_time( ...
    k, c0, omega, h, kp, time, Lx, Ly, Nx, Ny, g)
c = c0 .* exp(-1i .* omega .* time);
coeffs = make_coefficients(k, c, g, h);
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

function field = coefficient_field(k, coefficient, x)
field = real(sum(coefficient(:) .* exp(1i .* k(:) .* x), 1));
end

function coefficient = field_coefficients_at_targets(field, targetK, Lx)
N = numel(field);
dk = 2 .* pi ./ Lx;
spectrum = fft(field) ./ N;
coefficient = complex(zeros(size(targetK)));
for index = 1:numel(targetK)
    signedK = targetK(index);
    bin = mod(round(signedK ./ dk), N) + 1;
    value = 2 .* spectrum(bin);
    coefficient(index) = value;
end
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

function slopes = fit_slopes(results, kpDepth)
depthColumn = kpDepth(:);
rawEtaPower = zeros(size(depthColumn));
rawPhiPower = zeros(size(depthColumn));
correctedEtaPower = zeros(size(depthColumn));
correctedPhiPower = zeros(size(depthColumn));
dotCMismatchPower = zeros(size(depthColumn));
dotPhiMismatchPower = zeros(size(depthColumn));
for depthIndex = 1:numel(kpDepth)
    mask = results.kp_d == kpDepth(depthIndex);
    x = log(results.amplitude_scale(mask));
    rawEtaPower(depthIndex) = fit_power(x, ...
        results.raw_eta_nonprimary_rms(mask));
    rawPhiPower(depthIndex) = fit_power(x, ...
        results.raw_phiS_nonprimary_rms(mask));
    correctedEtaPower(depthIndex) = fit_power(x, ...
        results.corrected_eta_nonprimary_rms(mask));
    correctedPhiPower(depthIndex) = fit_power(x, ...
        results.corrected_phiS_nonprimary_rms(mask));
    dotCMismatchPower(depthIndex) = fit_power(x, ...
        results.dotC_absolute_mismatch(mask));
    dotPhiMismatchPower(depthIndex) = fit_power(x, ...
        results.dotPhiS_absolute_mismatch(mask));
end
slopes = table(depthColumn, rawEtaPower, rawPhiPower, ...
    correctedEtaPower, correctedPhiPower, dotCMismatchPower, ...
    dotPhiMismatchPower, ...
    'VariableNames', {'kp_d', 'raw_eta_power', 'raw_phiS_power', ...
    'corrected_eta_power', 'corrected_phiS_power', ...
    'dotC_mismatch_power', 'dotPhiS_mismatch_power'});
end

function power = fit_power(logScale, values)
fit = polyfit(logScale, log(values), 1);
power = fit(1);
end

function plot_results(results, kpDepth, pngPath)
colors = lines(numel(kpDepth));
figureHandle = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100, 100, 1100, 430]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
hold on;
for depthIndex = 1:numel(kpDepth)
    mask = results.kp_d == kpDepth(depthIndex);
    loglog(results.amplitude_scale(mask), ...
        results.dotC_relative_mismatch(mask), '-o', ...
        'Color', colors(depthIndex, :), 'LineWidth', 1.4, ...
        'DisplayName', sprintf('k_p d = %.1f', kpDepth(depthIndex)));
end
grid on;
xlabel('amplitude scale \lambda');
ylabel('relative coefficient mismatch');
title('Zakharov dot b_K(0) versus Euler inference');
legend('Location', 'northwest');
nexttile;
hold on;
for depthIndex = 1:numel(kpDepth)
    mask = results.kp_d == kpDepth(depthIndex);
    loglog(results.amplitude_scale(mask), ...
        results.corrected_phiS_nonprimary_rms(mask), '-o', ...
        'Color', colors(depthIndex, :), 'LineWidth', 1.4, ...
        'DisplayName', sprintf('k_p d = %.1f', kpDepth(depthIndex)));
end
grid on;
xlabel('amplitude scale \lambda');
ylabel('corrected nonprimary residual RMS');
title('After Hamiltonian target velocity: O(\lambda^4)');
legend('Location', 'northwest');
exportgraphics(figureHandle, pngPath, 'Resolution', 180);
close(figureHandle);
end
