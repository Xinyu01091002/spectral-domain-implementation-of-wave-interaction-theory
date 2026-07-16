% Compare phase-locked and retained-free third-order difference sectors for a Gaussian wave group.
% The retained-free branch uses prescribed O(a^3) target data and deliberately
% skips the MF12 phase-locked third-order subharmonic transfer functions.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 1;
h = 30;
Ux = 0;
Uy = 0;
order = 3;
Lx = 2*pi*128;
Ly = 2*pi;
Nx = 512;
Ny = 1;
t = 0.37;

% Five-component single-direction reduction of the repository Gaussian group.
kpSource = 0.0279;
kwSource = 0.004606;
relativeWidth = kwSource / kpSource;
offsetLabels = -2:2;
offsets = offsetLabels * relativeWidth;
a = 0.04 * exp(-0.5 * (offsets / relativeWidth).^2);
b = zeros(size(a));
epsValues = [1/20, 1/30, 1/40, 1/60, 1/80, 1/100];

etaPhaseLocked = zeros(size(epsValues));
phiPhaseLocked = zeros(size(epsValues));
etaRetainedFree = zeros(size(epsValues));
phiRetainedFree = zeros(size(epsValues));

for q = 1:numel(epsValues)
    kx = 1 + offsets * epsValues(q);
    ky = zeros(size(kx));
    coeffs = mf12_direct_coefficients(order, g, h, a, b, kx, ky, Ux, Uy);

    % Standard carrier-only phase-locked MF12 third subharmonics.
    coeffs.third_order_subharmonic_mode = 'include';
    [etaInclude, phiInclude] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);

    % Baseline with the phase-locked third subharmonic branches omitted.
    coeffs.third_order_subharmonic_mode = 'skip';
    coeffs = mf12_set_target_free_modes(coeffs, []);
    [etaSkip, phiSkip] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);

    % A finite independently prescribed target spectrum at every third-order
    % difference target.  It has the same target wavenumber catalogue as the
    % MF12 subharmonic sector, but no beta or detuning denominator.
    targetFree = finite_gaussian_target_spectrum(a, kx, ky, 1/2);
    coeffs = mf12_set_target_free_modes(coeffs, targetFree);
    [etaFree, phiFree] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);

    etaPhaseLocked(q) = etaInclude(1,1) - etaSkip(1,1);
    phiPhaseLocked(q) = phiInclude(1,1) - phiSkip(1,1);
    etaRetainedFree(q) = etaFree(1,1) - etaSkip(1,1);
    phiRetainedFree(q) = phiFree(1,1) - phiSkip(1,1);
end

assert(all(isfinite([etaPhaseLocked, phiPhaseLocked, etaRetainedFree, phiRetainedFree])), ...
    'Non-finite comparison result.');

results = table(epsValues(:), etaPhaseLocked(:), phiPhaseLocked(:), ...
    etaRetainedFree(:), phiRetainedFree(:), ...
    'VariableNames', {'epsilon', 'eta_phase_locked', 'phi_phase_locked', ...
    'eta_retained_free', 'phi_retained_free'});
csvPath = fullfile(scriptDir, 'target_free_gaussian_wavegroup_third_subharmonic.csv');
writetable(results, csvPath);

fig = figure('Color', 'w', 'Position', [100, 100, 950, 430]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
loglog(epsValues, abs(etaPhaseLocked), 'o-', 'LineWidth', 1.4, ...
    'Color', [0.75 0.16 0.12], 'MarkerFaceColor', [0.75 0.16 0.12]); hold on;
loglog(epsValues, abs(etaRetainedFree), 's-', 'LineWidth', 1.4, ...
    'Color', [0.04 0.38 0.56], 'MarkerFaceColor', [0.04 0.38 0.56]);
set(gca, 'XDir', 'reverse'); grid on;
xlabel('Gaussian bandwidth parameter \epsilon'); ylabel('|\eta_{3,sub}(0,0)|');
legend({'phase-locked MF12', 'retained free target'}, 'Location', 'northwest');
title('Third-order difference elevation');

nexttile;
loglog(epsValues, abs(phiPhaseLocked), 'o-', 'LineWidth', 1.4, ...
    'Color', [0.75 0.16 0.12], 'MarkerFaceColor', [0.75 0.16 0.12]); hold on;
loglog(epsValues, abs(phiRetainedFree), 's-', 'LineWidth', 1.4, ...
    'Color', [0.04 0.38 0.56], 'MarkerFaceColor', [0.04 0.38 0.56]);
set(gca, 'XDir', 'reverse'); grid on;
xlabel('Gaussian bandwidth parameter \epsilon'); ylabel('|\phi_{3,sub}(0,0)|');
legend({'phase-locked MF12', 'retained free target'}, 'Location', 'northwest');
title('Third-order difference potential');

pngPath = fullfile(scriptDir, 'target_free_gaussian_wavegroup_third_subharmonic.png');
exportgraphics(fig, pngPath, 'Resolution', 180);

fprintf('Gaussian target-free third-subharmonic comparison\n');
fprintf('  max |eta phase-locked| = %.8g\n', max(abs(etaPhaseLocked)));
fprintf('  max |eta retained-free| = %.8g\n', max(abs(etaRetainedFree)));
fprintf('  CSV: %s\n', csvPath);
fprintf('  Figure: %s\n', pngPath);
fprintf(['PASS: compared the phase-locked MF12 sector against a finite, ', ...
    'independently prescribed retained target spectrum.\n']);

function targetFree = finite_gaussian_target_spectrum(a, kx, ky, scale)
% Catalogue all repeated and all-distinct third-order difference targets.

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
