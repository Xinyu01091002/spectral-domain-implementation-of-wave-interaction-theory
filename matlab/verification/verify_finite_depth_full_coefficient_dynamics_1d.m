% Full coefficient-level finite-depth dynamics closure at t=0.
%
% Starting from the completed-MF12 instantaneous zero section, add only
% the Hamiltonian time derivatives that require no new instantaneous data:
%   1. nonprimary target-free velocities from off-diagonal Zakharov T;
%   2. primary self/cross regular nonlinear frequencies from 2H+R.
% Every nonzero Fourier mode of the physical Euler residual must then be
% O(lambda^4).  K=0 surface-potential gauge is the only projected mode.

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
targetCorrectedEtaRms = zeros(rowCount, 1);
targetCorrectedPhiRms = zeros(rowCount, 1);
fullEtaRms = zeros(rowCount, 1);
fullPhiRms = zeros(rowCount, 1);
coordinateClosedEtaRms = zeros(rowCount, 1);
coordinateClosedPhiRms = zeros(rowCount, 1);
primaryDotCAbsoluteMismatch = zeros(rowCount, 1);
primaryDotCRelativeMismatch = zeros(rowCount, 1);
primaryDotPsiAbsoluteMismatch = zeros(rowCount, 1);
primaryDotPsiRelativeMismatch = zeros(rowCount, 1);
maximumDiagonalPathSpread = zeros(rowCount, 1);

row = 0;
for depthIndex = 1:numel(kpDepth)
    h = kpDepth(depthIndex) ./ kp;
    omega = janssen_finite_depth_omega_1d(k, g, h);
    mu = -g ./ omega;
    for scaleIndex = 1:numel(amplitudeScales)
        row = row + 1;
        lambda = amplitudeScales(scaleIndex);
        depthColumn(row) = kpDepth(depthIndex);
        scaleColumn(row) = lambda;
        c = lambda .* baseAmplitude .* weights .* exp(1i .* phases);
        coeffs = make_coefficients(k, c, g, h);

        [eta, psi] = reconstruct_at_time( ...
            k, c, omega, h, kp, 0, Lx, Ly, Nx, Ny, g);
        % Periodic zero-current Stokes gauge: the mean surface level and
        % uniform current are both zero.  Do not mix in A17's modulated
        % induced-mean set-down here.
        [etaT, psiT] = five_point_time_derivative( ...
            k, c, omega, h, kp, dt, Lx, Ly, Nx, Ny, g);
        [etaEuler, psiEuler] = finite_depth_euler_rhs_cubic_1d( ...
            eta, psi, Lx, g, h);
        etaResidual = etaT - etaEuler;
        psiResidual = psiT - psiEuler;

        dynamics = janssen_fd_complete_t0_dynamics_1d(coeffs, kp);
        targetVelocity = dynamics.target;
        etaTargetField = coefficient_field(targetVelocity.kx, ...
            targetVelocity.dotEtaCoefficient, x);
        psiTargetField = coefficient_field(targetVelocity.kx, ...
            targetVelocity.dotPhiSCoefficient, x);
        etaAfterTarget = etaResidual + etaTargetField;
        psiAfterTarget = psiResidual + psiTargetField;

        frequency = dynamics.frequency;
        dotCPrimary = dynamics.primary.dotC.';
        dotPsiPrimary = dynamics.primary.dotPhiSCoefficient.';
        etaPrimaryField = coefficient_field(k, dotCPrimary, x);
        psiPrimaryField = coefficient_field(k, dotPsiPrimary, x);
        etaFullResidual = etaAfterTarget + etaPrimaryField;
        psiFullResidual = psiAfterTarget + psiPrimaryField;

        % The existing finite-depth diagonal phiS map was assembled in a
        % Stokes/A17 convention.  Determine the deterministic primary
        % cubic potential-coordinate correction required by the kinematic
        % equation after the Hamiltonian frequency is fixed, then test it
        % independently in the dynamic equation.
        completion = janssen_fd_primary_potential_completion_1d( ...
            etaFullResidual, k, omega, g, Lx);
        deltaPsiPrimary = completion.deltaPsiCoefficient;
        psiCoordinateField = coefficient_field( ...
            k, deltaPsiPrimary, x);
        psiCoordinateTField = coefficient_field( ...
            k, -1i .* omega(:) .* deltaPsiPrimary, x);
        psiWithCoordinateCorrection = psi + psiCoordinateField;
        [etaEulerCorrected, psiEulerCorrected] = ...
            finite_depth_euler_rhs_cubic_1d( ...
            eta, psiWithCoordinateCorrection, Lx, g, h);
        etaCoordinateClosed = etaT + etaTargetField ...
            + etaPrimaryField - etaEulerCorrected;
        psiCoordinateClosed = psiT + psiCoordinateTField ...
            + psiTargetField + psiPrimaryField - psiEulerCorrected;

        rawEtaRms(row) = rms(remove_zero(etaResidual));
        rawPhiRms(row) = rms(remove_zero(psiResidual));
        targetCorrectedEtaRms(row) = rms(remove_zero(etaAfterTarget));
        targetCorrectedPhiRms(row) = rms(remove_zero(psiAfterTarget));
        fullEtaRms(row) = rms(remove_zero(etaFullResidual));
        fullPhiRms(row) = rms(remove_zero(psiFullResidual));
        coordinateClosedEtaRms(row) = ...
            rms(remove_zero(etaCoordinateClosed));
        coordinateClosedPhiRms(row) = ...
            rms(remove_zero(psiCoordinateClosed));

        primaryEtaResidualCoefficient = field_coefficients_at_targets( ...
            etaAfterTarget, k, Lx);
        primaryPsiResidualCoefficient = field_coefficients_at_targets( ...
            psiAfterTarget, k, Lx);
        eulerSolvabilityFrequency = (primaryEtaResidualCoefficient + ...
            1i .* omega(:) .* primaryPsiResidualCoefficient ./ g) ./ ...
            (2i .* c(:));
        inferredDotC = -1i .* eulerSolvabilityFrequency .* c(:);
        inferredDotPsi = 1i .* mu(:) .* inferredDotC;
        differenceC = inferredDotC - dotCPrimary(:);
        differencePsi = inferredDotPsi - dotPsiPrimary(:);
        primaryDotCAbsoluteMismatch(row) = rms(abs(differenceC));
        primaryDotCRelativeMismatch(row) = norm(differenceC) ./ ...
            max(norm(inferredDotC) + norm(dotCPrimary), eps);
        primaryDotPsiAbsoluteMismatch(row) = rms(abs(differencePsi));
        primaryDotPsiRelativeMismatch(row) = norm(differencePsi) ./ ...
            max(norm(inferredDotPsi) + norm(dotPsiPrimary), eps);
        maximumDiagonalPathSpread(row) = max( ...
            frequency.relativePathSpread, [], 'all', 'omitnan');
    end
end

results = table(depthColumn, scaleColumn, rawEtaRms, rawPhiRms, ...
    targetCorrectedEtaRms, targetCorrectedPhiRms, fullEtaRms, ...
    fullPhiRms, coordinateClosedEtaRms, coordinateClosedPhiRms, ...
    primaryDotCAbsoluteMismatch, ...
    primaryDotCRelativeMismatch, primaryDotPsiAbsoluteMismatch, ...
    primaryDotPsiRelativeMismatch, maximumDiagonalPathSpread, ...
    'VariableNames', {'kp_d', 'amplitude_scale', ...
    'raw_eta_nonzero_rms', 'raw_phiS_nonzero_rms', ...
    'target_corrected_eta_nonzero_rms', ...
    'target_corrected_phiS_nonzero_rms', ...
    'full_eta_nonzero_rms', 'full_phiS_nonzero_rms', ...
    'coordinate_closed_eta_nonzero_rms', ...
    'coordinate_closed_phiS_nonzero_rms', ...
    'primary_dotC_absolute_mismatch', ...
    'primary_dotC_relative_mismatch', ...
    'primary_dotPhiS_absolute_mismatch', ...
    'primary_dotPhiS_relative_mismatch', ...
    'maximum_diagonal_T_relative_path_spread'});
slopes = fit_slopes(results, kpDepth);

assert(all(slopes.coordinate_closed_eta_power > 3.85) && ...
    all(slopes.coordinate_closed_phiS_power > 3.85), ...
    'finite_depth_full_dynamics:fullResidualOrder', ...
    'The complete nonzero Euler residual is not O(lambda^4).');
assert(all(slopes.primary_dotC_mismatch_power > 4.8) && ...
    all(slopes.primary_dotPhiS_mismatch_power > 4.8), ...
    'finite_depth_full_dynamics:frequencySolvability', ...
    'The regular primary frequency failed the Euler solvability gate.');
assert(all(results.maximum_diagonal_T_relative_path_spread < 2e-6), ...
    'finite_depth_full_dynamics:diagonalPath', ...
    'The diagonal physical T limit failed its path-independence gate.');

csvPath = fullfile(scriptDirectory, ...
    'finite_depth_full_coefficient_dynamics_1d.csv');
slopePath = fullfile(scriptDirectory, ...
    'finite_depth_full_coefficient_dynamics_1d_slopes.csv');
pngPath = fullfile(scriptDirectory, ...
    'finite_depth_full_coefficient_dynamics_1d.png');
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
coefficient = complex(zeros(numel(targetK), 1));
for index = 1:numel(targetK)
    bin = mod(round(targetK(index) ./ dk), N) + 1;
    coefficient(index) = 2 .* spectrum(bin);
end
end

function field = remove_zero(field)
spectrum = fft(field);
spectrum(1) = 0;
field = real(ifft(spectrum));
end

function slopes = fit_slopes(results, kpDepth)
depthColumn = kpDepth(:);
rawEtaPower = zeros(size(depthColumn));
rawPhiPower = zeros(size(depthColumn));
targetEtaPower = zeros(size(depthColumn));
targetPhiPower = zeros(size(depthColumn));
fullEtaPower = zeros(size(depthColumn));
fullPhiPower = zeros(size(depthColumn));
coordinateClosedEtaPower = zeros(size(depthColumn));
coordinateClosedPhiPower = zeros(size(depthColumn));
primaryDotCMismatchPower = zeros(size(depthColumn));
primaryDotPhiMismatchPower = zeros(size(depthColumn));
for depthIndex = 1:numel(kpDepth)
    mask = results.kp_d == kpDepth(depthIndex);
    x = log(results.amplitude_scale(mask));
    rawEtaPower(depthIndex) = fit_power(x, ...
        results.raw_eta_nonzero_rms(mask));
    rawPhiPower(depthIndex) = fit_power(x, ...
        results.raw_phiS_nonzero_rms(mask));
    targetEtaPower(depthIndex) = fit_power(x, ...
        results.target_corrected_eta_nonzero_rms(mask));
    targetPhiPower(depthIndex) = fit_power(x, ...
        results.target_corrected_phiS_nonzero_rms(mask));
    fullEtaPower(depthIndex) = fit_power(x, ...
        results.full_eta_nonzero_rms(mask));
    fullPhiPower(depthIndex) = fit_power(x, ...
        results.full_phiS_nonzero_rms(mask));
    coordinateClosedEtaPower(depthIndex) = fit_power(x, ...
        results.coordinate_closed_eta_nonzero_rms(mask));
    coordinateClosedPhiPower(depthIndex) = fit_power(x, ...
        results.coordinate_closed_phiS_nonzero_rms(mask));
    primaryDotCMismatchPower(depthIndex) = fit_power(x, ...
        results.primary_dotC_absolute_mismatch(mask));
    primaryDotPhiMismatchPower(depthIndex) = fit_power(x, ...
        results.primary_dotPhiS_absolute_mismatch(mask));
end
slopes = table(depthColumn, rawEtaPower, rawPhiPower, ...
    targetEtaPower, targetPhiPower, fullEtaPower, fullPhiPower, ...
    coordinateClosedEtaPower, coordinateClosedPhiPower, ...
    primaryDotCMismatchPower, primaryDotPhiMismatchPower, ...
    'VariableNames', {'kp_d', 'raw_eta_power', 'raw_phiS_power', ...
    'target_corrected_eta_power', 'target_corrected_phiS_power', ...
    'full_eta_power', 'full_phiS_power', ...
    'coordinate_closed_eta_power', 'coordinate_closed_phiS_power', ...
    'primary_dotC_mismatch_power', ...
    'primary_dotPhiS_mismatch_power'});
end

function power = fit_power(logScale, values)
fit = polyfit(logScale, log(values), 1);
power = fit(1);
end

function plot_results(results, kpDepth, pngPath)
colors = lines(numel(kpDepth));
figureHandle = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100, 100, 1120, 430]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
hold on;
for depthIndex = 1:numel(kpDepth)
    mask = results.kp_d == kpDepth(depthIndex);
    loglog(results.amplitude_scale(mask), ...
        results.primary_dotC_relative_mismatch(mask), '-o', ...
        'Color', colors(depthIndex, :), 'LineWidth', 1.4, ...
        'DisplayName', sprintf('k_p d = %.1f', kpDepth(depthIndex)));
end
grid on;
xlabel('amplitude scale \lambda');
ylabel('relative primary-velocity mismatch');
title('Regular 2H+R frequency versus Euler solvability');
legend('Location', 'northwest');
nexttile;
hold on;
for depthIndex = 1:numel(kpDepth)
    mask = results.kp_d == kpDepth(depthIndex);
    loglog(results.amplitude_scale(mask), ...
        results.coordinate_closed_phiS_nonzero_rms(mask), '-o', ...
        'Color', colors(depthIndex, :), 'LineWidth', 1.4, ...
        'DisplayName', sprintf('k_p d = %.1f', kpDepth(depthIndex)));
end
grid on;
xlabel('amplitude scale \lambda');
ylabel('complete nonzero residual RMS');
title('Complete coefficient closure: O(\lambda^4)');
legend('Location', 'northwest');
exportgraphics(figureHandle, pngPath, 'Resolution', 180);
close(figureHandle);
end
