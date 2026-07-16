% Compare two finite third-order corrections for a narrow semi-Gaussian group.
%
% The MF12 curve is the retained-coordinate, target-free reconstruction:
%     eta_MF12,3sub = eta(skip + prescribed target-free modes) - eta(skip).
% The reference curve is the deep-water narrow-band Stokes eta_31 term:
%     eta_31 = Re{-(1/8) k_p^2 |A|^2 A exp(i k_p x)}.
% For A=a this reduces exactly to -(1/8) k_p^2 a^3 cos(k_p x).
% No Janssen coefficient or kernel is used here.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 9.81;
kp = 0.0279;
omegaP = sqrt(g * kp);
h = 100 / kp;                 % k_p h=100: effectively deep water.
kwScale = str2double(getenv('MF12_KW_SCALE'));
if ~isfinite(kwScale) || kwScale <= 0
    kwScale = 1;
end
kwLeft = 0.004606 * kwScale;
alpha = 8;
kwRight = sqrt(kp^2 / (2 * log(10^alpha))) * kwScale;
Akp = 0.12;
Afocus = Akp / kp;
Lx = str2double(getenv('MF12_LX'));
if ~isfinite(Lx) || Lx <= 0
    Lx = 4000;
end
Ly = 100;
Nx = max(2048, 2^nextpow2(Lx / 2)); % retain dx no coarser than the baseline.
Ny = 1;
dk = 2*pi / Lx;
t = 0;

% Same physical semi-Gaussian, FFT-grid-aligned primary spectrum as before.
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
a = Afocus * shape * dk / sum(shape * dk); % sum(a)=Afocus at the focus.
b = zeros(size(a));

coeffs = mf12_direct_coefficients(3, g, h, a, b, kx, ky, 0, 0);
coeffs.third_order_subharmonic_mode = 'skip';
[etaSkip, phiSkip, X] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);

% Independent finite target coordinates.  This is the same prescribed test
% catalogue used for the retained-MF12 waveform; it is not a Janssen closure.
targetFree = finite_target_catalogue(a, kx, ky, -0.5 * kp^2);
phiModel = lower(strtrim(getenv('MF12_TARGET_PHI_MODEL')));
if isempty(phiModel)
    phiModel = 'linear';
end
if strcmp(phiModel, 'task1_narrowband')
    % Task-1 deep-water canonical pair gives psi31/eta31=-3*omega_p/k_p
    % in the (hC,pC) conventions used by the retained target interface.
    targetDirection = sign(targetFree.kx);
    targetFree.pC = -3 * omegaP / kp .* targetDirection .* targetFree.hC;
    targetFree.pS = -3 * omegaP / kp .* targetDirection .* targetFree.hS;
elseif ~strcmp(phiModel, 'linear')
    error('Unknown MF12_TARGET_PHI_MODEL: %s', phiModel);
end
coeffs = mf12_set_target_free_modes(coeffs, targetFree);
[etaWithTargets, phiWithTargets] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);

x = X(1, :);
x(x > Lx/2) = x(x > Lx/2) - Lx;
[x, order] = sort(x);
etaMF12Third = etaWithTargets(1, order) - etaSkip(1, order);
phiMF12Third = phiWithTargets(1, order) - phiSkip(1, order);

% Analytic narrow-band envelope: eta_11=Re{A(x) exp(i k_p x)} at t=0.
Aenv = sum(a(:) .* exp(1i * (kx(:) - kp) * x), 1);
etaStokes31 = real((-1/8) * kp^2 .* abs(Aenv).^2 .* Aenv .* exp(1i * kp * x));
% Task-1 canonical surface-potential coefficient: psi_31=-3/8*k*omega*r^3*sin(kx-omega*t).
phiStokes31 = imag((-3/8) * kp * omegaP .* abs(Aenv).^2 .* Aenv .* exp(1i * kp * x));

fig = figure('Color', 'w', 'Position', [100, 100, 1180, 800]);
subplot(2, 1, 1);
plot(x, etaMF12Third, 'Color', [0.04 0.38 0.56], 'LineWidth', 1.25); hold on;
plot(x, etaStokes31, 'Color', [0.80 0.22 0.12], 'LineWidth', 1.05);
grid on; xlim([-800, 800]); xlabel('x (m)'); ylabel('\eta^{(3)} (m)');
legend({'retained MF12 target-free third subharmonics', ...
    'deep-water narrow-band Stokes \eta_{31}'}, 'Location', 'northwest');
title({ 'Third-order waveform comparison at t=0 (different spectral support)', ...
    sprintf('Deep water: k_p h=100, k_p=%.4f m^{-1}, k_w=%.4f m^{-1}, A k_p=%.3f, N=%d', ...
    kp, kwLeft, Akp, numel(a)) });

subplot(2, 1, 2);
plot(x, phiMF12Third, 'Color', [0.04 0.38 0.56], 'LineWidth', 1.25); hold on;
plot(x, phiStokes31, 'Color', [0.80 0.22 0.12], 'LineWidth', 1.05);
grid on; xlim([-800, 800]); xlabel('x (m)'); ylabel('\phi_S^{(3)} (m^2/s)');
legend({'retained MF12 target-free third subharmonics', ...
    'deep-water narrow-band Stokes \psi_{31}'}, 'Location', 'northwest');
title('Canonical surface-potential comparison; no eta- or phi-based coefficient fitting');
tag = sprintf('kwscale%s_lx%s_phi%s', strrep(num2str(kwScale, '%.4g'), '.', 'p'), ...
    strrep(num2str(Lx, '%.5g'), '.', 'p'), phiModel);
pngPath = fullfile(scriptDir, ['deepwater_retained_mf12_thirdsubharmonic_vs_stokes31_narrowband_' tag '.png']);
exportgraphics(fig, pngPath, 'Resolution', 180);

fprintf('Wrote %s\n', pngPath);
fprintf('Components=%d; focused linear crest=%.8g m; k_p h=%.8g; dk=%.8g 1/m; kw scale=%.8g\n', ...
    numel(a), sum(a), kp*h, dk, kwScale);
fprintf('retained target surface-potential model: %s\n', phiModel);
fprintf('max |eta^(3)| {MF12 retained target-free, Stokes eta31} = {%.8g, %.8g} m\n', ...
    max(abs(etaMF12Third)), max(abs(etaStokes31)));
focus = abs(x) <= 250;
fitScale = dot(etaMF12Third(focus), etaStokes31(focus)) / dot(etaStokes31(focus), etaStokes31(focus));
fitCorr = corrcoef(etaMF12Third(focus), etaStokes31(focus));
fprintf('focus-window least-squares MF12/Stokes scale=%.8g; correlation=%.8g\n', ...
    fitScale, fitCorr(1, 2));
phiFitScale = dot(phiMF12Third(focus), phiStokes31(focus)) / dot(phiStokes31(focus), phiStokes31(focus));
phiFitCorr = corrcoef(phiMF12Third(focus), phiStokes31(focus));
fprintf('max |phi^(3)| {MF12 retained target-free, Stokes psi31} = {%.8g, %.8g} m^2/s\n', ...
    max(abs(phiMF12Third)), max(abs(phiStokes31)));
fprintf('phi focus-window least-squares MF12/Stokes scale=%.8g; correlation=%.8g\n', ...
    phiFitScale, phiFitCorr(1, 2));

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
keep = hypot(tfKx, tfKy) > 1e-12; % the zero mode is set-down/mean, not a free target wave.
targetFree.kx = tfKx(keep);
targetFree.ky = tfKy(keep);
targetFree.hC = tfHC(keep);
targetFree.hS = zeros(size(targetFree.hC));
end
