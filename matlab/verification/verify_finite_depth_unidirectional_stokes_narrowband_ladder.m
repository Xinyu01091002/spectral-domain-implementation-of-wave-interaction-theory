% Strictly unidirectional finite-depth narrow-band coalescence gate.
%
% Three true canonical atoms with fixed coherent crest amplitude are
% contracted symmetrically onto k_p.  The finite-depth MF12 H_K=0 atomic
% reconstruction is compared with the N=1 Janssen A13--A17/Stokes branch.
% This is a strict 1-D limit; no directional or area average is used.

scriptDirectory = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(scriptDirectory);
run(fullfile(matlabDirectory, 'setup_paths.m'));

g = 9.81;
kp = 1;
kpDepth = [0.6, 0.8, 1, 2, 5];
relativeHalfWidths = [0.2, 0.1, 0.05, 0.025, 0.0125];
weights = [0.25, 0.5, 0.25];
crestAmplitude = 0.05;
carrierWavelength = 2 .* pi ./ kp;
baseNx = 4096;
Ly = 2 .* pi;
Ny = 1;

rowCount = numel(kpDepth) .* numel(relativeHalfWidths);
depthColumn = zeros(rowCount, 1);
widthColumn = zeros(rowCount, 1);
etaFullError = zeros(rowCount, 1);
phiFullError = zeros(rowCount, 1);
etaNonlinearError = zeros(rowCount, 1);
phiNonlinearError = zeros(rowCount, 1);
etaReferenceScale = zeros(rowCount, 1);
phiReferenceScale = zeros(rowCount, 1);
etaFirstClusterError = zeros(rowCount, 1);
etaSecondClusterError = zeros(rowCount, 1);
etaThirdClusterError = zeros(rowCount, 1);
phiFirstClusterError = zeros(rowCount, 1);
phiSecondClusterError = zeros(rowCount, 1);
phiThirdClusterError = zeros(rowCount, 1);

figureHandle = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [60, 60, 1500, 900]);
layout = tiledlayout(2, numel(kpDepth), ...
    'TileSpacing', 'compact', 'Padding', 'compact');
colors = lines(numel(relativeHalfWidths));

row = 0;
for depthIndex = 1:numel(kpDepth)
    h = kpDepth(depthIndex) ./ kp;
    etaCurves = cell(size(relativeHalfWidths));
    phiCurves = cell(size(relativeHalfWidths));
    localCoordinate = cell(size(relativeHalfWidths));

    for widthIndex = 1:numel(relativeHalfWidths)
        row = row + 1;
        halfWidth = relativeHalfWidths(widthIndex) .* kp;
        % All carrier and interaction wavenumbers are exact FFT bins.
        Lx = 2 .* pi ./ halfWidth;
        Nx = max(baseNx, 2 .^ nextpow2(128 ./ halfWidth));
        x0 = Lx ./ 2;
        k = kp + [-halfWidth, 0, halfWidth];
        c = crestAmplitude .* weights .* exp(-1i .* k .* x0);
        coeffs = primitive_coefficients(k, c, g, h);
        [etaNarrow, phiNarrow, X] = ...
            mf12_canonical_t0_surface_fd_atoms_1d( ...
            coeffs, kp, Lx, Ly, Nx, Ny);

        cReference = crestAmplitude .* exp(-1i .* kp .* x0);
        referenceCoeffs = primitive_coefficients( ...
            kp, cReference, g, h);
        [etaReference, phiReference] = ...
            mf12_canonical_t0_surface_fd_atoms_1d( ...
            referenceCoeffs, kp, Lx, Ly, Nx, Ny);

        x = X(1, :);
        local = abs(x - x0) <= 2 .* carrierWavelength;
        etaLinearNarrow = real(sum(c(:) .* ...
            exp(1i .* k(:) .* x), 1));
        omega = sqrt(g .* k .* tanh(h .* k));
        phiLinearNarrow = real(sum(1i .* ...
            (-omega(:) ./ (k(:) .* tanh(h .* k(:)))) .* ...
            c(:) .* exp(1i .* k(:) .* x), 1));
        etaLinearReference = real(cReference .* exp(1i .* kp .* x));
        omegaReference = sqrt(g .* kp .* tanh(h .* kp));
        muReference = -omegaReference ./ (kp .* tanh(h .* kp));
        phiLinearReference = real(1i .* muReference .* ...
            cReference .* exp(1i .* kp .* x));

        etaNonlinearNarrow = etaNarrow - etaLinearNarrow;
        etaNonlinearReference = etaReference - etaLinearReference;
        phiNonlinearNarrow = phiNarrow - phiLinearNarrow;
        phiNonlinearReference = phiReference - phiLinearReference;

        etaFullError(row) = max(abs( ...
            etaNarrow(local) - etaReference(local)));
        phiFullError(row) = max(abs( ...
            phiNarrow(local) - phiReference(local)));
        etaNonlinearError(row) = max(abs( ...
            etaNonlinearNarrow(local) - etaNonlinearReference(local)));
        phiNonlinearError(row) = max(abs( ...
            phiNonlinearNarrow(local) - phiNonlinearReference(local)));
        etaReferenceScale(row) = max(abs(etaNonlinearReference(local)));
        phiReferenceScale(row) = max(abs(phiNonlinearReference(local)));
        [etaFirstClusterError(row), etaSecondClusterError(row), ...
            etaThirdClusterError(row)] = harmonic_cluster_errors( ...
            etaNarrow, etaReference, halfWidth, kp, Lx, x0);
        [phiFirstClusterError(row), phiSecondClusterError(row), ...
            phiThirdClusterError(row)] = harmonic_cluster_errors( ...
            phiNarrow, phiReference, halfWidth, kp, Lx, x0);
        depthColumn(row) = kpDepth(depthIndex);
        widthColumn(row) = relativeHalfWidths(widthIndex);

        etaCurves{widthIndex} = etaNarrow(local);
        phiCurves{widthIndex} = phiNarrow(local);
        localCoordinate{widthIndex} = ...
            (x(local) - x0) ./ carrierWavelength;
        if widthIndex == numel(relativeHalfWidths)
            etaReferencePlot = etaReference(local);
            phiReferencePlot = phiReference(local);
            referenceCoordinate = localCoordinate{widthIndex};
        end
    end

    nexttile(layout, depthIndex);
    hold on;
    for widthIndex = 1:numel(relativeHalfWidths)
        plot(localCoordinate{widthIndex}, etaCurves{widthIndex}, ...
            'Color', colors(widthIndex, :), 'LineWidth', 1.0);
    end
    plot(referenceCoordinate, etaReferencePlot, 'k--', 'LineWidth', 1.8);
    grid on;
    title(sprintf('$k_p d=%.1f$', kpDepth(depthIndex)), ...
        'Interpreter', 'latex');
    xlabel('$(x-x_0)/\lambda_p$', 'Interpreter', 'latex');
    if depthIndex == 1
        ylabel('$\eta(x,0)$', 'Interpreter', 'latex');
    end

    nexttile(layout, numel(kpDepth) + depthIndex);
    hold on;
    for widthIndex = 1:numel(relativeHalfWidths)
        plot(localCoordinate{widthIndex}, phiCurves{widthIndex}, ...
            'Color', colors(widthIndex, :), 'LineWidth', 1.0);
    end
    plot(referenceCoordinate, phiReferencePlot, 'k--', 'LineWidth', 1.8);
    grid on;
    xlabel('$(x-x_0)/\lambda_p$', 'Interpreter', 'latex');
    if depthIndex == 1
        ylabel('$\phi^S(x,0)$', 'Interpreter', 'latex');
    end
end

legendLabels = arrayfun(@(value) sprintf('delta k/k_p = %.3f', value), ...
    relativeHalfWidths, 'UniformOutput', false);
legendLabels{end + 1} = 'single-wave Stokes/A17 branch';
legend(nexttile(layout, 1), legendLabels, ...
    'Location', 'northoutside', 'NumColumns', 2);
title(layout, { ...
    'Strict 1-D finite-depth MF12 narrow-band diagnostic', ...
    ['Oscillatory harmonic clusters approach Stokes/A17; ', ...
    'the full field retains a finite-depth low-mode convention difference']});

results = table(depthColumn, widthColumn, etaFullError, phiFullError, ...
    etaNonlinearError, phiNonlinearError, ...
    etaNonlinearError ./ max(etaReferenceScale, eps), ...
    phiNonlinearError ./ max(phiReferenceScale, eps), ...
    etaFirstClusterError, etaSecondClusterError, etaThirdClusterError, ...
    phiFirstClusterError, phiSecondClusterError, phiThirdClusterError, ...
    'VariableNames', {'kp_d', 'relative_half_width', ...
    'max_eta_full_error', 'max_phiS_full_error', ...
    'max_eta_nonlinear_error', 'max_phiS_nonlinear_error', ...
    'relative_eta_nonlinear_error', 'relative_phiS_nonlinear_error', ...
    'eta_first_cluster_error', 'eta_second_cluster_error', ...
    'eta_third_cluster_error', 'phiS_first_cluster_error', ...
    'phiS_second_cluster_error', 'phiS_third_cluster_error'});

pngPath = fullfile(scriptDirectory, ...
    'finite_depth_unidirectional_stokes_narrowband_ladder.png');
csvPath = fullfile(scriptDirectory, ...
    'finite_depth_unidirectional_stokes_narrowband_ladder.csv');
exportgraphics(figureHandle, pngPath, 'Resolution', 180);
close(figureHandle);
writetable(results, csvPath);
disp(results);
fprintf('Wrote %s\n', pngPath);
fprintf('Wrote %s\n', csvPath);

function coeffs = primitive_coefficients(k, c, g, h)
coeffs = struct('g', g, 'h', h, ...
    'a', real(c), 'b', imag(c), ...
    'kx', k, 'ky', zeros(size(k)), ...
    'Ux', 0, 'Uy', 0);
end

function [firstError, secondError, thirdError] = ...
    harmonic_cluster_errors(field, reference, halfWidth, kp, Lx, x0)
Nx = numel(field);
dk = 2 .* pi ./ Lx;
kGrid = (0:Nx-1) .* dk;
fieldSpectrum = fft(field) ./ Nx;
referenceSpectrum = fft(reference) ./ Nx;
errors = zeros(1, 3);
for harmonic = 1:3
    mask = abs(kGrid - harmonic .* kp) <= 3.1 .* halfWidth;
    fieldCluster = sum(fieldSpectrum(mask) .* ...
        exp(1i .* kGrid(mask) .* x0));
    referenceCluster = sum(referenceSpectrum(mask) .* ...
        exp(1i .* kGrid(mask) .* x0));
    errors(harmonic) = abs(fieldCluster - referenceCluster);
end
firstError = errors(1);
secondError = errors(2);
thirdError = errors(3);
end
