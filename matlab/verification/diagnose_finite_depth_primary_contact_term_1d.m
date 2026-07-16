% Diagnose the missing finite-depth trivial-interaction contact term.
%
% For each ordered pair (target i, action j), infer the cubic cross-action
% frequency from the Euler solvability combination
%
%   r_eta + i omega_i r_psi/g = 2 i nu_i c_i,
%
% subtract the ordinary collinear point limit of Zakharov T, and test
% whether the remainder factorizes as k_i U_j.  Such factorization is the
% signature of a uniform action-induced mean current, not an adjustable
% target-dependent frequency fit.

scriptDirectory = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(scriptDirectory);
run(fullfile(matlabDirectory, 'setup_paths.m'));

g = 9.81;
kp = 1;
kpDepth = [0.6, 1, 2, 5];
actionK = [0.75, 1, 1.4];
targetK = [0.65, 0.85, 1.15, 1.3, 1.55];
amplitudeScales = [0.5, 0.25, 0.125, 0.0625];
baseAmplitude = 0.04;
targetWeight = 0.55;
actionWeight = 0.8;
Lx = 80 .* pi;
Ly = 2 .* pi;
Nx = 4096;
Ny = 1;
dt = 2e-5;

rowCount = numel(kpDepth) .* numel(actionK) .* numel(targetK);
depthColumn = zeros(rowCount, 1);
actionColumn = zeros(rowCount, 1);
targetColumn = zeros(rowCount, 1);
eulerCrossCoefficient = zeros(rowCount, 1);
pointwiseCrossCoefficient = zeros(rowCount, 1);
missingFrequencyCoefficient = zeros(rowCount, 1);
inferredCurrentCoefficient = zeros(rowCount, 1);
fitRelativeError = zeros(rowCount, 1);
eulerSelfCoefficient = zeros(rowCount, 1);
analyticSelfCoefficient = zeros(rowCount, 1);

row = 0;
for depthIndex = 1:numel(kpDepth)
    h = kpDepth(depthIndex) ./ kp;
    for actionIndex = 1:numel(actionK)
        kj = actionK(actionIndex);
        for targetIndex = 1:numel(targetK)
            ki = targetK(targetIndex);
            if abs(ki - kj) < 1e-12
                continue;
            end
            row = row + 1;
            normalizedEuler = zeros(size(amplitudeScales));
            normalizedSelf = zeros(size(amplitudeScales));
            for scaleIndex = 1:numel(amplitudeScales)
                lambda = amplitudeScales(scaleIndex);
                ci = lambda .* baseAmplitude .* targetWeight .* exp(0.23i);
                cj = lambda .* baseAmplitude .* actionWeight .* exp(-0.41i);
                pairFrequency = infer_target_frequency( ...
                    [ki, kj], [ci, cj], 1, g, h, kp, dt, ...
                    Lx, Ly, Nx, Ny);
                singleFrequency = infer_target_frequency( ...
                    ki, ci, 1, g, h, kp, dt, Lx, Ly, Nx, Ny);
                normalizedEuler(scaleIndex) = ...
                    (pairFrequency - singleFrequency) ./ abs(cj) .^ 2;
                normalizedSelf(scaleIndex) = singleFrequency ./ abs(ci) .^ 2;
            end

            % The retained field is third order.  Its omitted fourth-order
            % residual produces an O(lambda) error after division by
            % c_i |c_j|^2, so extrapolate linearly to lambda=0.
            fit = polyfit(amplitudeScales, real(normalizedEuler), 1);
            eulerCoefficient = fit(end);
            fitted = polyval(fit, amplitudeScales);
            relativeFit = norm(real(normalizedEuler) - fitted) ./ ...
                max(norm(real(normalizedEuler)), eps);
            selfFit = polyfit(amplitudeScales, real(normalizedSelf), 1);
            selfAtom = janssen_finite_depth_single_wave_action_1d( ...
                ki, g, h);

            omegaJ = janssen_finite_depth_omega_1d(kj, g, h);
            fSquaredJ = omegaJ ./ (2 .* g);
            diagonal = janssen_fd_zakharov_diagonal_cross_1d( ...
                ki, kj, g, h);
            tOne = mean([diagonal.placementOne.pathOneLimit, ...
                diagonal.placementOne.pathTwoLimit]);
            tTwo = mean([diagonal.placementTwo.pathOneLimit, ...
                diagonal.placementTwo.pathTwoLimit]);
            pointwiseCoefficient = (tOne + tTwo) ./ ...
                (4 .* fSquaredJ);
            missing = eulerCoefficient - pointwiseCoefficient;

            depthColumn(row) = kpDepth(depthIndex);
            actionColumn(row) = kj;
            targetColumn(row) = ki;
            eulerCrossCoefficient(row) = eulerCoefficient;
            pointwiseCrossCoefficient(row) = pointwiseCoefficient;
            missingFrequencyCoefficient(row) = missing;
            inferredCurrentCoefficient(row) = missing ./ ki;
            fitRelativeError(row) = relativeFit;
            eulerSelfCoefficient(row) = selfFit(end);
            analyticSelfCoefficient(row) = selfAtom.nonlinearFrequency;
        end
    end
end

depthColumn = depthColumn(1:row);
actionColumn = actionColumn(1:row);
targetColumn = targetColumn(1:row);
eulerCrossCoefficient = eulerCrossCoefficient(1:row);
pointwiseCrossCoefficient = pointwiseCrossCoefficient(1:row);
missingFrequencyCoefficient = missingFrequencyCoefficient(1:row);
inferredCurrentCoefficient = inferredCurrentCoefficient(1:row);
fitRelativeError = fitRelativeError(1:row);
eulerSelfCoefficient = eulerSelfCoefficient(1:row);
analyticSelfCoefficient = analyticSelfCoefficient(1:row);
results = table(depthColumn, actionColumn, targetColumn, ...
    eulerCrossCoefficient, pointwiseCrossCoefficient, ...
    missingFrequencyCoefficient, inferredCurrentCoefficient, ...
    fitRelativeError, eulerSelfCoefficient, analyticSelfCoefficient, ...
    'VariableNames', {'kp_d', 'action_k', ...
    'target_k', 'euler_cross_frequency_per_action', ...
    'pointwise_T_cross_frequency_per_action', ...
    'missing_frequency_per_action', ...
    'inferred_uniform_current_per_action', ...
    'amplitude_extrapolation_relative_error', ...
    'euler_self_frequency_per_action', ...
    'analytic_self_frequency_per_action'});

groupRows = numel(kpDepth) .* numel(actionK);
summaryDepth = zeros(groupRows, 1);
summaryAction = zeros(groupRows, 1);
meanCurrent = zeros(groupRows, 1);
singleWaveMissingCurrent = zeros(groupRows, 1);
relativeCurrentSpread = zeros(groupRows, 1);
group = 0;
for depthIndex = 1:numel(kpDepth)
    for actionIndex = 1:numel(actionK)
        group = group + 1;
        mask = results.kp_d == kpDepth(depthIndex) & ...
            results.action_k == actionK(actionIndex);
        values = results.inferred_uniform_current_per_action(mask);
        kj = actionK(actionIndex);
        normalizedSingle = zeros(size(amplitudeScales));
        for scaleIndex = 1:numel(amplitudeScales)
            lambda = amplitudeScales(scaleIndex);
            cj = lambda .* baseAmplitude .* actionWeight .* exp(-0.41i);
            normalizedSingle(scaleIndex) = infer_target_frequency( ...
                kj, cj, 1, g, kpDepth(depthIndex) ./ kp, kp, dt, ...
                Lx, Ly, Nx, Ny) ./ abs(cj) .^ 2;
        end
        singleFit = polyfit(amplitudeScales, real(normalizedSingle), 1);
        actionAtom = janssen_finite_depth_single_wave_action_1d( ...
            kj, g, kpDepth(depthIndex) ./ kp);
        summaryDepth(group) = kpDepth(depthIndex);
        summaryAction(group) = actionK(actionIndex);
        meanCurrent(group) = mean(values);
        singleWaveMissingCurrent(group) = ...
            (singleFit(end) - actionAtom.nonlinearFrequency) ./ kj;
        relativeCurrentSpread(group) = (max(values) - min(values)) ./ ...
            max(abs(mean(values)), eps);
    end
end
summary = table(summaryDepth, summaryAction, meanCurrent, ...
    singleWaveMissingCurrent, ...
    relativeCurrentSpread, 'VariableNames', {'kp_d', 'action_k', ...
    'mean_inferred_current_per_action', ...
    'single_wave_euler_minus_analytic_current', ...
    'relative_target_spread'});

csvPath = fullfile(scriptDirectory, ...
    'finite_depth_primary_contact_term_1d.csv');
summaryPath = fullfile(scriptDirectory, ...
    'finite_depth_primary_contact_term_1d_summary.csv');
writetable(results, csvPath);
writetable(summary, summaryPath);
disp(results);
disp(summary);
fprintf('Wrote %s\n', csvPath);
fprintf('Wrote %s\n', summaryPath);

function frequency = infer_target_frequency( ...
    k, c, targetIndex, g, h, kp, dt, Lx, Ly, Nx, Ny)
omega = janssen_finite_depth_omega_1d(k, g, h);
[eta, psi] = reconstruct_at_time( ...
    k, c, omega, h, kp, 0, Lx, Ly, Nx, Ny, g);
eta = eta + self_mean(make_coefficients(k, c, g, h));
[etaT, psiT] = five_point_time_derivative( ...
    k, c, omega, h, kp, dt, Lx, Ly, Nx, Ny, g);
[etaEuler, psiEuler] = finite_depth_euler_rhs_cubic_1d( ...
    eta, psi, Lx, g, h);
rEta = field_coefficient(etaT - etaEuler, k(targetIndex), Lx);
rPsi = field_coefficient(psiT - psiEuler, k(targetIndex), Lx);
solvability = rEta + 1i .* omega(targetIndex) .* rPsi ./ g;
frequency = solvability ./ (2i .* c(targetIndex));
end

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

function coefficient = field_coefficient(field, targetK, Lx)
N = numel(field);
dk = 2 .* pi ./ Lx;
spectrum = fft(field) ./ N;
bin = mod(round(targetK ./ dk), N) + 1;
coefficient = 2 .* spectrum(bin);
end
