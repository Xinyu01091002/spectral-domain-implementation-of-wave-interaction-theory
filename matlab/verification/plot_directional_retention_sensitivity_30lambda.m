% PLOT_DIRECTIONAL_RETENTION_SENSITIVITY_30LAMBDA
% Response-only R1-C04 evidence for a directional MF12 wave group on a
% 30-lambda by 30-lambda periodic domain.  Only the centreline is plotted.

clc; clear; close all;
scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
repoDir = fileparts(matlabDir);
run(fullfile(matlabDir, 'setup_paths.m'));
outDir = fullfile(repoDir, 'outputs');
if ~exist(outDir, 'dir'), mkdir(outDir); end
setenv('MF12_PROGRESS', '0');

g = 9.81;
kp = 0.0279;
h = 1 / kp;
lambda_p = 2*pi / kp;
Lx = 30 * lambda_p;
Ly = 30 * lambda_p;
Nx = 512;
Ny = 512;
Ux = 0; Uy = 0;
t_eval = 24.0;
Akp = 0.35;
A_focus_total = Akp / kp;
kw = 0.004606;
direction_sigma = deg2rad(5);
energy_keep_pct = [50, 70, 90, 95, 99, 99.9];

% Directional Gaussian wave group centred on the positive x direction.
dkx = 2*pi / Lx;
dky = 2*pi / Ly;
kx_idx = (-floor(Nx/2)):(ceil(Nx/2)-1);
ky_idx = (-floor(Ny/2)):(ceil(Ny/2)-1);
[KXI, KYI] = meshgrid(kx_idx, ky_idx);
kx_grid = KXI(:) * dkx;
ky_grid = KYI(:) * dky;
kmag = hypot(kx_grid, ky_grid);
theta = atan2(ky_grid, kx_grid);
radial = exp(-((kmag-kp).^2) ./ (2*kw^2));
directional = exp(-0.5*(angle(exp(1i*theta))/direction_sigma).^2);
W = radial .* directional;
half_plane = (kx_grid > 0) | (kx_grid == 0 & ky_grid > 0);
valid = half_plane & W > 1e-12 * max(W);
kx_all = kx_grid(valid); ky_all = ky_grid(valid); W_all = W(valid);
[W_sorted, order] = sort(W_all, 'descend');
cum_energy = cumsum(W_sorted.^2);
total_energy = cum_energy(end);

n_keep = zeros(numel(energy_keep_pct), 1);
for q = 1:numel(energy_keep_pct)
    n_keep(q) = find(cum_energy >= energy_keep_pct(q)/100 * total_energy, 1, 'first');
end
fprintf('Domain = %.3f lambda_p by %.3f lambda_p; grid = %d by %d (%.2f points/lambda).\n', ...
    Lx/lambda_p, Ly/lambda_p, Nx, Ny, Nx/(Lx/lambda_p));
fprintf('Energy thresholds and retained counts:\n');
disp(table(energy_keep_pct(:), n_keep, 'VariableNames', {'energy_percent','N_c'}));

x = (0:Nx-1) * (Lx/Nx);
eta_lines = cell(numel(energy_keep_pct), 1);
for q = 1:numel(energy_keep_pct)
    idx = order(1:n_keep(q));
    kx = kx_all(idx); ky = ky_all(idx); Wq = W_all(idx);
    % Equal prescribed focus amplitude at every cutoff.
    amp = Wq * (A_focus_total / max(sum(Wq), eps));
    phase = -(kx*(Lx/2) + ky*(Ly/2));
    a = amp .* cos(phase);
    b = amp .* sin(phase);

    fprintf('Computing %.1f%%, N_c=%d ...\n', energy_keep_pct(q), n_keep(q));
    coeffs = mf12_spectral_coefficients(3, g, h, a, b, kx, ky, Ux, Uy, ...
        struct('enable_subharmonic', false));
    coeffs.third_order_subharmonic_mode = 'skip';
    eta = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t_eval);
    eta_lines{q} = eta(Ny/2+1, :);
    clear coeffs eta
end

ref = eta_lines{end};
rel_l2 = zeros(size(n_keep));
rel_linf = zeros(size(n_keep));
for q = 1:numel(n_keep)
    delta = eta_lines{q} - ref;
    rel_l2(q) = norm(delta) / max(norm(ref), eps);
    rel_linf(q) = max(abs(delta)) / max(max(abs(ref)), eps);
end
[~, peak_idx] = max(abs(hilbert(ref)));
xn = (x - x(peak_idx)) / lambda_p;

fig = figure('Color','w','Units','centimeters','Position',[2 2 24 10]);
tl = tiledlayout(fig, 1, 2, 'Padding','compact', 'TileSpacing','compact');
colors = lines(numel(energy_keep_pct));
ax1 = nexttile(tl); hold(ax1, 'on');
for q = 1:numel(energy_keep_pct)
    style = '-'; width = 1.4;
    if q == numel(energy_keep_pct), style = '--'; width = 2.4; end
    plot(ax1, xn, eta_lines{q}, style, 'Color', colors(q,:), 'LineWidth', width, ...
        'DisplayName', sprintf('%.1f%% (N_c=%d)', energy_keep_pct(q), n_keep(q)));
end
hold(ax1, 'off'); xlim(ax1, [-8, 8]); grid(ax1,'on'); grid(ax1,'minor');
xlabel(ax1, '(x-x_{peak})/\lambda_p'); ylabel(ax1, '\eta (m)');
title(ax1, 'Directional wave-group centreline');
legend(ax1, 'Location','best', 'Box','off');
set(ax1, 'FontName','Times New Roman', 'FontSize',10, 'LineWidth',0.8, 'Box','on');

ax2 = nexttile(tl);
yyaxis(ax2,'left'); semilogy(ax2, energy_keep_pct, rel_l2, '-o', ...
    'LineWidth',2, 'MarkerFaceColor',colors(1,:)); ylabel(ax2, 'Relative L_2 error');
yyaxis(ax2,'right'); semilogy(ax2, energy_keep_pct, rel_linf, '-s', ...
    'LineWidth',2, 'MarkerFaceColor',colors(2,:)); ylabel(ax2, 'Relative maximum error');
grid(ax2,'on'); grid(ax2,'minor'); xlabel(ax2, 'Retained cumulative energy (%)');
title(ax2, 'Difference from 99.9% reference');
set(ax2, 'FontName','Times New Roman', 'FontSize',10, 'LineWidth',0.8, 'Box','on');
for q = 1:numel(n_keep)
    text(ax2, energy_keep_pct(q), rel_linf(q), sprintf('  N=%d', n_keep(q)), ...
        'FontSize',8, 'VerticalAlignment','bottom');
end
sgtitle(tl, 'Response-only retained-component sensitivity: directional MF12 wave group', ...
    'FontName','Times New Roman', 'FontSize',11, 'FontWeight','normal');
hide_axes_toolbar(fig);

outPng = fullfile(outDir, 'mf12_directional_retention_sensitivity_30lambda_r1c04.png');
outCsv = fullfile(outDir, 'mf12_directional_retention_sensitivity_30lambda_r1c04.csv');
exportgraphics(fig, outPng, 'Resolution',600);
T = table(energy_keep_pct(:), n_keep, rel_l2, rel_linf, ...
    'VariableNames', {'energy_keep_percent','N_c','relative_L2_error','relative_Linf_error'});
writetable(T, outCsv);
fprintf('Saved: %s\nSaved: %s\n', outPng, outCsv);

function hide_axes_toolbar(fig)
    ax_all = findall(fig, 'Type', 'axes');
    for ax = ax_all(:).'
        if isprop(ax, 'Toolbar'), ax.Toolbar.Visible = 'off'; end
    end
end
