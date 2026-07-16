% Spectral-domain waveforms for the phase-locked and retained-target versions of one Gaussian group.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 1;
h = 30;
Ux = 0;
Uy = 0;
order = 3;
kpSource = 0.0279;
kwSource = 0.004606;
relativeWidth = kwSource / kpSource;
epsBandwidth = 0.01;
offsetLabels = -2:2;
offsets = offsetLabels * relativeWidth;
a = 0.04 * exp(-0.5 * (offsets / relativeWidth).^2);
b = zeros(size(a));
kx = 1 + offsets * epsBandwidth;
ky = zeros(size(kx));
t = 0.37;

% Two envelope periods, with sufficient Nyquist range for the full MF12 field.
deltaK = relativeWidth * epsBandwidth;
Lx = 4*pi / deltaK;
Ly = 2*pi;
Nx = 16384;
Ny = 1;

coeffs = mf12_direct_coefficients(order, g, h, a, b, kx, ky, Ux, Uy);
coeffs.third_order_subharmonic_mode = 'include';
[etaPhaseLocked, phiPhaseLocked, X] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);

coeffs.third_order_subharmonic_mode = 'skip';
targetFree = finite_gaussian_target_spectrum(a, kx, ky, 1/2);
coeffs = mf12_set_target_free_modes(coeffs, targetFree);
[etaRetained, phiRetained] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);

x = X(1,:);
xCentered = x;
xCentered(x > Lx/2) = xCentered(x > Lx/2) - Lx;
[xCentered, permutation] = sort(xCentered);
etaPhaseLocked = etaPhaseLocked(1, permutation);
phiPhaseLocked = phiPhaseLocked(1, permutation);
etaRetained = etaRetained(1, permutation);
phiRetained = phiRetained(1, permutation);

omega1 = sqrt(g * kx .* tanh(h * kx));
mu = -omega1 ./ kx .* coth(h * kx);
theta = omega1(:) * t - kx(:) * xCentered;
etaLinear = sum(a(:) .* cos(theta), 1);
phiLinear = sum(mu(:) .* a(:) .* sin(theta), 1);

lambdaP = 2*pi;
xPlot = xCentered / lambdaP;
fig = figure('Color', 'w', 'Position', [80, 80, 1250, 760]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot(xPlot, etaPhaseLocked, 'Color', [0.75 0.16 0.12], 'LineWidth', 1.0); hold on;
plot(xPlot, etaRetained, 'Color', [0.04 0.38 0.56], 'LineWidth', 1.1);
grid on; xlabel('x / \lambda_p'); ylabel('\eta');
legend({'phase-locked MF12', 'retained target free'}, 'Location', 'northwest');
title('\eta: common physical scale');

nexttile;
plot(xPlot, etaLinear, 'Color', [0.25 0.25 0.25], 'LineWidth', 0.8); hold on;
plot(xPlot, etaRetained, 'Color', [0.04 0.38 0.56], 'LineWidth', 1.1);
grid on; xlabel('x / \lambda_p'); ylabel('\eta');
legend({'linear Gaussian group', 'retained target free'}, 'Location', 'northwest');
title('\eta: retained solution zoom');

nexttile;
plot(xPlot, phiPhaseLocked, 'Color', [0.75 0.16 0.12], 'LineWidth', 1.0); hold on;
plot(xPlot, phiRetained, 'Color', [0.04 0.38 0.56], 'LineWidth', 1.1);
grid on; xlabel('x / \lambda_p'); ylabel('\phi_S');
legend({'phase-locked MF12', 'retained target free'}, 'Location', 'northwest');
title('\phi_S: common physical scale');

nexttile;
plot(xPlot, phiLinear, 'Color', [0.25 0.25 0.25], 'LineWidth', 0.8); hold on;
plot(xPlot, phiRetained, 'Color', [0.04 0.38 0.56], 'LineWidth', 1.1);
grid on; xlabel('x / \lambda_p'); ylabel('\phi_S');
legend({'linear Gaussian group', 'retained target free'}, 'Location', 'northwest');
title('\phi_S: retained solution zoom');

sgtitle(sprintf(['Gaussian wave group: \\epsilon = %.3f, t = %.2f, ', ...
    'spectral-domain reconstruction'], epsBandwidth, t));
pngPath = fullfile(scriptDir, 'gaussian_wavegroup_phase_locked_vs_retained_waveforms.png');
exportgraphics(fig, pngPath, 'Resolution', 180);

fprintf('Wrote %s\n', pngPath);
fprintf('max |eta| {phase-locked, retained} = {%.8g, %.8g}\n', ...
    max(abs(etaPhaseLocked)), max(abs(etaRetained)));
fprintf('max |phi| {phase-locked, retained} = {%.8g, %.8g}\n', ...
    max(abs(phiPhaseLocked)), max(abs(phiRetained)));

function targetFree = finite_gaussian_target_spectrum(a, kx, ky, scale)
N = numel(a);
tfKx = [];
tfKy = [];
tfHC = [];
for n = 1:N
    for m = (n + 1):N
        tfKx(end + 1) = kx(n) - 2*kx(m); %#ok<AGROW>
        tfKy(end + 1) = ky(n) - 2*ky(m); %#ok<AGROW>
        tfHC(end + 1) = scale * a(n) * a(m)^2; %#ok<AGROW>
        tfKx(end + 1) = 2*kx(n) - kx(m); %#ok<AGROW>
        tfKy(end + 1) = 2*ky(n) - ky(m); %#ok<AGROW>
        tfHC(end + 1) = scale * a(n)^2 * a(m); %#ok<AGROW>
    end
end
for n = 1:N
    for m = (n + 1):N
        for signM = [1, -1]
            for p = (m + 1):N
                for signP = [1, -1]
                    if signM == 1 && signP == 1
                        continue;
                    end
                    tfKx(end + 1) = kx(n) + signM*kx(m) + signP*kx(p); %#ok<AGROW>
                    tfKy(end + 1) = ky(n) + signM*ky(m) + signP*ky(p); %#ok<AGROW>
                    tfHC(end + 1) = scale * a(n) * a(m) * a(p); %#ok<AGROW>
                end
            end
        end
    end
end
targetFree.kx = tfKx;
targetFree.ky = tfKy;
targetFree.hC = tfHC;
targetFree.hS = zeros(size(tfHC));
end
