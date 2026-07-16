% Low-cost finite-depth waveform comparison for the continuous-density map.
%
% The plotted sector is the complete one-conjugate cubic correction at
% t=0.  Janssen is evaluated independently as PV diagonal plus ordered
% off-diagonal R_h.  New MF12 uses the canonical H_K=0 wrapper.  The
% finite-depth single-wave Stokes/A17 envelope is an independent narrow-
% band comparator only; it is not inserted as a continuum contact term.

scriptDirectory = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(scriptDirectory);
run(fullfile(matlabDirectory, 'setup_paths.m'));

g = 9.81;
kp = 1;
depthParameters = [0.6, 1, 2, 5];
support = [0.55, 1.45];
primaryCount = 9;
dk = diff(support) ./ primaryCount;
k = support(1) + ((1:primaryCount) - 0.5) .* dk;
assert(any(abs(k - kp) < 1e-12), ...
    'finite_depth_density_waveform:peakNode', ...
    'The continuous-density grid must contain k_p.');

Lx = 20 .* pi;
Ly = 2 .* pi;
Nx = 512;
Ny = 1;
x0 = Lx ./ 2;
lambdaP = 2 .* pi ./ kp;

shape = exp(-0.5 .* ((k - kp) ./ 0.18).^2);
amplitudeMagnitude = sqrt(shape .* dk);
amplitudeMagnitude = 0.08 .* amplitudeMagnitude ./ sum(amplitudeMagnitude);
c = amplitudeMagnitude .* exp(-1i .* k .* x0);

rowCount = numel(depthParameters) .* Nx;
depthColumn = zeros(rowCount, 1);
xColumn = zeros(rowCount, 1);
etaJanssenColumn = zeros(rowCount, 1);
etaMF12Column = zeros(rowCount, 1);
etaStokesColumn = zeros(rowCount, 1);
phiJanssenColumn = zeros(rowCount, 1);
phiMF12Column = zeros(rowCount, 1);
phiStokesColumn = zeros(rowCount, 1);

maximumEtaDifference = zeros(numel(depthParameters), 1);
maximumPhiDifference = zeros(numel(depthParameters), 1);
maximumEtaJanssen = zeros(numel(depthParameters), 1);
maximumPhiJanssen = zeros(numel(depthParameters), 1);
maximumEtaStokes = zeros(numel(depthParameters), 1);
maximumPhiStokes = zeros(numel(depthParameters), 1);

figureHandle = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [40, 60, 1900, 900]);
layout = tiledlayout(2, numel(depthParameters), ...
    'TileSpacing', 'compact', 'Padding', 'compact');
navy = [0.05, 0.25, 0.52];
red = [0.78, 0.16, 0.14];
orange = [0.90, 0.52, 0.08];

for depthIndex = 1:numel(depthParameters)
    h = depthParameters(depthIndex) ./ kp;
    coeffs = struct('g', g, 'h', h, 'a', real(c), 'b', imag(c), ...
        'kx', k, 'ky', zeros(size(k)), 'Ux', 0, 'Uy', 0);

    % New MF12 H_K=0 coordinate sector from the complete wrapper.
    [~, ~, X, ~, mf12Parts] = ...
        mf12_canonical_t0_surface_fd_density_1d( ...
        coeffs, kp, support, Lx, Ly, Nx, Ny);
    x = X(1, :);
    etaMF12Diagonal = field_from_coefficients(k, ...
        mf12Parts.primary_coordinate_map.dEtaDiagonal, x);
    phiMF12Diagonal = field_from_coefficients(k, ...
        -1i .* mf12Parts.primary_coordinate_map.phiSCubic, x);
    etaMF12 = etaMF12Diagonal ...
        + mf12Parts.eta_regular_third_difference;
    phiMF12 = phiMF12Diagonal ...
        + mf12Parts.phi_regular_third_difference;

    % Independent Janssen assembly: PV diagonal plus ordered off-diagonal.
    [~, ~, janssenMap] = ...
        janssen_fd_action_density_primary_map_1d( ...
        real(c), imag(c), k, support, g, h, kp);
    [etaOff, phiOff] = ...
        janssen_finite_depth_ordered_offdiagonal_spectral_1d( ...
        coeffs, kp, Lx, Nx);
    etaJanssen = field_from_coefficients( ...
        k, janssenMap.dEtaDiagonal, x) + reshape(etaOff, 1, []);
    phiJanssen = field_from_coefficients( ...
        k, -1i .* janssenMap.phiSCubic, x) + reshape(phiOff, 1, []);

    % Independent finite-depth single-wave Stokes/A17 envelope comparator.
    envelope = sum(c(:) .* exp(1i .* (k(:) - kp) .* x), 1);
    carrierEnvelope = abs(envelope).^2 .* envelope .* exp(1i .* kp .* x);
    stokes = janssen_finite_depth_single_wave_action_1d(kp, g, h);
    etaStokes = real(stokes.etaSelf .* carrierEnvelope);
    phiStokes = imag(stokes.phiSSelf .* carrierEnvelope);

    maximumEtaDifference(depthIndex) = max(abs(etaMF12 - etaJanssen));
    maximumPhiDifference(depthIndex) = max(abs(phiMF12 - phiJanssen));
    maximumEtaJanssen(depthIndex) = max(abs(etaJanssen));
    maximumPhiJanssen(depthIndex) = max(abs(phiJanssen));
    maximumEtaStokes(depthIndex) = max(abs(etaStokes));
    maximumPhiStokes(depthIndex) = max(abs(phiStokes));
    assert(all(isfinite([etaMF12, phiMF12, etaJanssen, ...
        phiJanssen, etaStokes, phiStokes])) && ...
        maximumEtaDifference(depthIndex) < 2e-12 && ...
        maximumPhiDifference(depthIndex) < 2e-12, ...
        'finite_depth_density_waveform:closure', ...
        'New MF12 does not coincide with independently assembled Janssen R_h.');

    row = (depthIndex - 1) .* Nx + (1:Nx);
    depthColumn(row) = depthParameters(depthIndex);
    xColumn(row) = (x - x0) ./ lambdaP;
    etaJanssenColumn(row) = etaJanssen;
    etaMF12Column(row) = etaMF12;
    etaStokesColumn(row) = etaStokes;
    phiJanssenColumn(row) = phiJanssen;
    phiMF12Column(row) = phiMF12;
    phiStokesColumn(row) = phiStokes;

    focus = abs(x - x0) <= 4 .* lambdaP;
    nexttile(layout, depthIndex);
    plot((x(focus) - x0) ./ lambdaP, etaJanssen(focus), ...
        'Color', navy, 'LineWidth', 1.8);
    hold on;
    plot((x(focus) - x0) ./ lambdaP, etaMF12(focus), '--', ...
        'Color', red, 'LineWidth', 1.15);
    plot((x(focus) - x0) ./ lambdaP, etaStokes(focus), ':', ...
        'Color', orange, 'LineWidth', 1.6);
    yline(0, 'Color', [0.65, 0.65, 0.65], 'LineWidth', 0.6);
    grid on;
    title(sprintf('k_p d = %.1f', depthParameters(depthIndex)));
    xlabel('(x-x_0)/\lambda_p');
    if depthIndex == 1
        ylabel('$\eta_3^{(1\bar{1})}\ \mathrm{(m)}$', ...
            'Interpreter', 'latex');
        legend({'Janssen R_h', 'new MF12, H_K=0', ...
            'finite-depth Stokes/A17'}, ...
            'Location', 'northoutside', 'NumColumns', 1);
    end

    nexttile(layout, numel(depthParameters) + depthIndex);
    plot((x(focus) - x0) ./ lambdaP, phiJanssen(focus), ...
        'Color', navy, 'LineWidth', 1.8);
    hold on;
    plot((x(focus) - x0) ./ lambdaP, phiMF12(focus), '--', ...
        'Color', red, 'LineWidth', 1.15);
    plot((x(focus) - x0) ./ lambdaP, phiStokes(focus), ':', ...
        'Color', orange, 'LineWidth', 1.6);
    yline(0, 'Color', [0.65, 0.65, 0.65], 'LineWidth', 0.6);
    grid on;
    xlabel('(x-x_0)/\lambda_p');
    if depthIndex == 1
        ylabel('$\phi^S_3{}^{(1\bar{1})}\ \mathrm{(m^2/s)}$', ...
            'Interpreter', 'latex');
    end
end

title(layout, { ...
    'Finite-depth continuous-density cubic waveforms (N=9, t=0)', ...
    'Global k_p d \geq 0.6; low-k bins retained; Stokes/A17 is comparator only'});

pngPath = fullfile(scriptDirectory, ...
    'finite_depth_density_janssen_mf12_stokes.png');
exportgraphics(figureHandle, pngPath, 'Resolution', 180);
close(figureHandle);

waveforms = table(depthColumn, xColumn, ...
    etaJanssenColumn, etaMF12Column, etaStokesColumn, ...
    phiJanssenColumn, phiMF12Column, phiStokesColumn, ...
    'VariableNames', {'kp_d', 'x_over_lambda_p', ...
    'eta_janssen_R_h', 'eta_new_mf12_H0', 'eta_stokes_A17', ...
    'phiS_janssen_R_h', 'phiS_new_mf12_H0', 'phiS_stokes_A17'});
csvPath = fullfile(scriptDirectory, ...
    'finite_depth_density_janssen_mf12_stokes.csv');
writetable(waveforms, csvPath);

summary = table(depthParameters(:), maximumEtaDifference, ...
    maximumPhiDifference, maximumEtaJanssen, maximumPhiJanssen, ...
    maximumEtaStokes, maximumPhiStokes, ...
    'VariableNames', {'kp_d', 'max_eta_mf12_minus_janssen', ...
    'max_phiS_mf12_minus_janssen', 'max_abs_eta_janssen', ...
    'max_abs_phiS_janssen', 'max_abs_eta_stokes', ...
    'max_abs_phiS_stokes'});
summaryPath = fullfile(scriptDirectory, ...
    'finite_depth_density_janssen_mf12_stokes_summary.csv');
writetable(summary, summaryPath);

disp(summary);
fprintf('Wrote %s\n', pngPath);
fprintf('Wrote %s\n', csvPath);
fprintf('Wrote %s\n', summaryPath);

function field = field_from_coefficients(k, coefficient, x)
field = real(sum(coefficient(:) .* exp(1i .* k(:) .* x), 1));
end
