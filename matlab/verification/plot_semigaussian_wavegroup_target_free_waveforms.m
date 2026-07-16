% Physical-scale semi-Gaussian wave-group waveforms using the spectral MF12 path.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 9.81;
kp = 0.0279;
kph = str2double(getenv('MF12_KPH'));
if ~isfinite(kph) || kph <= 0
    kph = 10;
end
h = kph / kp;
kwLeft = 0.004606;
alpha = 8;
kwRight = sqrt(kp^2 / (2 * log(10^alpha)));
Akp = 0.12;
Afocus = Akp / kp;
Ux = 0;
Uy = 0;
Lx = 4000;
Ly = 100;
Nx = 2048;
Ny = 1;
t = 0;
dk = 2*pi / Lx;

% FFT-grid-aligned semi-Gaussian primary spectrum, truncated below 1e-3 of peak.
kIndex = ceil((kp - 4*kwLeft) / dk):floor((kp + 4*kwRight) / dk);
kx = kIndex * dk;
ky = zeros(size(kx));
width = kwRight * ones(size(kx));
width(kx < kp) = kwLeft;
shape = exp(-(kx - kp).^2 ./ (2 * width.^2));
keep = shape >= 1e-3;
kx = kx(keep);
ky = ky(keep);
shape = shape(keep);

% This is the local semi-Gaussian focused-amplitude normalization: sum(a)=Afocus.
a = Afocus * shape * dk / sum(shape * dk);
b = zeros(size(a));
omega = sqrt(g * kx .* tanh(h * kx));

coeffs = mf12_direct_coefficients(3, g, h, a, b, kx, ky, Ux, Uy);
coeffs.third_order_subharmonic_mode = 'include';
[etaPhaseLocked, ~, X] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);

coeffs.third_order_subharmonic_mode = 'skip';
[etaSkip, ~] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);
targetFree = finite_target_catalogue(a, kx, ky, 0.5 * kp^2);
coeffs = mf12_set_target_free_modes(coeffs, targetFree);
[etaRetained, ~] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);

x = X(1,:);
x(x > Lx/2) = x(x > Lx/2) - Lx;
[x, ordering] = sort(x);
etaPhaseLocked = etaPhaseLocked(1, ordering);
etaSkip = etaSkip(1, ordering);
etaRetained = etaRetained(1, ordering);
etaLinear = sum(a(:) .* cos(-kx(:) * x), 1);
etaThirdPhaseLocked = etaPhaseLocked - etaSkip;
etaThirdRetained = etaRetained - etaSkip;

fig = figure('Color', 'w', 'Position', [80, 80, 1180, 940]);
tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot(kx / kp, shape / max(shape), 'o-', 'Color', [0.10 0.35 0.65], 'LineWidth', 1.2, ...
    'MarkerFaceColor', [0.10 0.35 0.65]);
grid on; xlabel('k / k_p'); ylabel('normalized amplitude shape');
title(sprintf('Semi-Gaussian input: k_p=%.4f m^{-1}, k_p h=%.3g, k_w=%.4f m^{-1}, \\alpha=%g, N=%d', ...
    kp, kph, kwLeft, alpha, numel(kx)));

nexttile;
plot(x, etaLinear, 'Color', [0.25 0.25 0.25], 'LineWidth', 1.0); hold on;
plot(x, etaRetained, 'Color', [0.04 0.38 0.56], 'LineWidth', 1.2);
grid on; xlim([-800, 800]); xlabel('x (m)'); ylabel('\eta (m)');
legend({'linear semi-Gaussian group', 'retained finite target spectrum'}, 'Location', 'northwest');
title('Physical wave-group waveform: retained-coordinate reconstruction');

nexttile;
plot(x, etaPhaseLocked, 'Color', [0.75 0.16 0.12], 'LineWidth', 1.0);
grid on; xlim([-800, 800]); xlabel('x (m)'); ylabel('\eta (m)');
title('Same input with carrier-only phase-locked MF12 third subharmonics');

nexttile;
plot(x, etaThirdPhaseLocked, 'Color', [0.75 0.16 0.12], 'LineWidth', 1.0); hold on;
plot(x, etaThirdRetained, 'Color', [0.04 0.38 0.56], 'LineWidth', 1.2);
grid on; xlim([-800, 800]); xlabel('x (m)'); ylabel('\eta_{3,sub} (m)');
legend({'phase-locked MF12: include - skip', 'retained target: skip + target - skip'}, ...
    'Location', 'northwest');
title('Third-order difference/subharmonic sector only');

sgtitle(sprintf('Spectral-domain reconstruction at t=0; focused linear crest sum = %.3f m', sum(a)));
pngPath = fullfile(scriptDir, sprintf('semigaussian_kph%s_phase_locked_vs_retained_waveforms.png', ...
    strrep(num2str(kph, '%.6g'), '.', 'p')));
exportgraphics(fig, pngPath, 'Resolution', 180);

fprintf('Semi-Gaussian physical waveform written to %s\n', pngPath);
fprintf('Components=%d, focused linear crest=%.8g m\n', numel(kx), sum(a));
fprintf('max |eta| {phase-locked, retained} = {%.8g, %.8g} m\n', ...
    max(abs(etaPhaseLocked)), max(abs(etaRetained)));
fprintf('max |eta_3sub| {phase-locked, retained} = {%.8g, %.8g} m\n', ...
    max(abs(etaThirdPhaseLocked)), max(abs(etaThirdRetained)));

function targetFree = finite_target_catalogue(a, kx, ky, scale)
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
keep = hypot(targetFree.kx, targetFree.ky) > 1e-12;
targetFree.kx = targetFree.kx(keep);
targetFree.ky = targetFree.ky(keep);
targetFree.hC = targetFree.hC(keep);
targetFree.hS = targetFree.hS(keep);
end
