clc; clear; close all;
scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
repoDir = fileparts(matlabDir);
run(fullfile(matlabDir, 'setup_paths.m'));
outDir = fullfile(repoDir, 'outputs');
if ~exist(outDir, 'dir'), mkdir(outDir); end

% Manuscript directional crossing-sea case.  This script is response evidence
% for R3-C05 and intentionally mirrors plot_phi3_wavegroup_lines.m.
g = 9.81;
Ux = 0;
Uy = 0;
Lx = 3000;
Ly = 3000;
Nx = 256;
Ny = 256;
t = 24.0;

rng(1234);
dkx = 2*pi/Lx;
dky = 2*pi/Ly;

kx_idx_all = (-floor(Nx/2)):(ceil(Nx/2)-1);
ky_idx_all = (-floor(Ny/2)):(ceil(Ny/2)-1);
[KXI, KYI] = meshgrid(kx_idx_all, ky_idx_all);
kx_all = KXI(:) * dkx;
ky_all = KYI(:) * dky;
kmag_all = hypot(kx_all, ky_all);
theta_all = atan2(ky_all, kx_all);

keep = (kx_all > 0) | (kx_all == 0 & ky_all > 0);
kx_all = kx_all(keep);
ky_all = ky_all(keep);
kmag_all = kmag_all(keep);
theta_all = theta_all(keep);

kp = 0.0279;
h = 1 / kp;
lambda_p = 2*pi / kp;
Akp = 0.35;
kw_left = 0.004606;
kw_right = kw_left;
A_focus_total = Akp / kp;
kw_vec = kw_right * ones(size(kmag_all));
kw_vec(kmag_all <= kp) = kw_left;
Sk = exp(-((kmag_all - kp).^2) ./ (2 * kw_vec.^2));
D1 = gaussian_spreading(theta_all - deg2rad(45), 5);
D2 = gaussian_spreading(theta_all - deg2rad(-45), 5);
W = Sk .* (0.5 * D1 + 0.5 * D2);

[W_sorted, idx_sort] = sort(W, 'descend');
cum_energy = cumsum(W_sorted);
energy_keep_frac = 0.99;
N_energy = find(cum_energy >= energy_keep_frac * cum_energy(end), 1, 'first');
% Preview cap only: retain the same physical spectrum, grid, and evaluation
% time as the manuscript case.  Raise this to 150 for the formal R3-C05
% evidence run after visual approval of this figure design.
max_components = 60;
N = min(N_energy, max_components);
idx = idx_sort(1:N);
kx = kx_all(idx);
ky = ky_all(idx);

% Focused phase at domain center
amp = W(idx);
amp = amp * (A_focus_total / max(sum(amp), eps));
xf = Lx/2;
yf = Ly/2;
omega_lin = sqrt(g*hypot(kx,ky).*tanh(h*hypot(kx,ky)));
phase = -(kx*xf + ky*yf);
a = amp .* cos(phase);
b = amp .* sin(phase);

x = (0:Nx-1) * (Lx/Nx);
y = (0:Ny-1) * (Ly/Ny);
[X, Y] = meshgrid(x, y);

% Order-wise decomposition coefficients
c1 = mf12_direct_coefficients(1, g, h, a, b, kx, ky, Ux, Uy);
c2 = mf12_direct_coefficients(2, g, h, a, b, kx, ky, Ux, Uy);
c3 = mf12_direct_coefficients(3, g, h, a, b, kx, ky, Ux, Uy);

% Decomposed eta components (Direct)
eta1_d = eta_component_direct('first', c1, X, Y, t);
eta2sup_d = eta_component_direct('second_super', c2, X, Y, t);
eta2sub_d = eta_component_direct('second_sub', c2, X, Y, t);
eta3_d = eta_component_direct('third_super', c3, X, Y, t);

% Decomposed eta components (Spectral)
eta1_s = eta_component_spectral('first', c1, Lx, Ly, Nx, Ny, t);
eta2sup_s = eta_component_spectral('second_super', c2, Lx, Ly, Nx, Ny, t);
eta2sub_s = eta_component_spectral('second_sub', c2, Lx, Ly, Nx, Ny, t);
eta3_s = eta_component_spectral('third_super', c3, Lx, Ly, Nx, Ny, t);

% Centerline/diagonal extraction
[~, iyc] = min(abs(y - Ly/2));
center_d = {eta1_d(iyc,:), eta2sup_d(iyc,:), eta2sub_d(iyc,:), eta3_d(iyc,:)};
center_s = {eta1_s(iyc,:), eta2sup_s(iyc,:), eta2sub_s(iyc,:), eta3_s(iyc,:)};

Ldiag = min(Lx, Ly);
s = linspace(0, Ldiag, Nx);
diag_d = {
    interp2(X, Y, eta1_d, s, s, 'linear'), ...
    interp2(X, Y, eta2sup_d, s, s, 'linear'), ...
    interp2(X, Y, eta2sub_d, s, s, 'linear'), ...
    interp2(X, Y, eta3_d, s, s, 'linear')
};
diag_s = {
    interp2(X, Y, eta1_s, s, s, 'linear'), ...
    interp2(X, Y, eta2sup_s, s, s, 'linear'), ...
    interp2(X, Y, eta2sub_s, s, s, 'linear'), ...
    interp2(X, Y, eta3_s, s, s, 'linear')
};

labels = {'first harmonic', 'second superharmonic', 'second subharmonic', 'third superharmonic'};

% Display coordinates are centred on the envelope peak of the computed total
% elevation, independently for the centreline and diagonal cuts.
eta_total_center_d = center_d{1} + center_d{2} + center_d{3} + center_d{4};
eta_total_center_s = center_s{1} + center_s{2} + center_s{3} + center_s{4};
eta_total_diag_d = diag_d{1} + diag_d{2} + diag_d{3} + diag_d{4};
eta_total_diag_s = diag_s{1} + diag_s{2} + diag_s{3} + diag_s{4};
[~, ix_peak_d] = max(local_envelope(eta_total_center_d));
[~, ix_peak_s] = max(local_envelope(eta_total_center_s));
[~, is_peak_d] = max(local_envelope(eta_total_diag_d));
[~, is_peak_s] = max(local_envelope(eta_total_diag_s));
x_center_plot = 0.5 * (x(ix_peak_d) + x(ix_peak_s));
s_center_plot = 0.5 * (s(is_peak_d) + s(is_peak_s));

half_window_lambda = 3.5;
xn = (x - x_center_plot) / lambda_p;
sn = (s - s_center_plot) / lambda_p;
xwin_n = [-half_window_lambda, half_window_lambda];
swin_n = [-half_window_lambda, half_window_lambda];

fprintf('Crossing-sea eta decomposed compare (Direct vs Spectral):\n');
fprintf('  Preview uses %d retained components (99%% energy would select %d).\n', N, N_energy);
for j = 1:4
    e_c = center_d{j} - center_s{j};
    e_d = diag_d{j} - diag_s{j};
    fprintf('  %-20s: center max|diff|=%.3e, diag max|diff|=%.3e\n', labels{j}, max(abs(e_c)), max(abs(e_d)));
end

% Style
c_direct = [0.06, 0.33, 0.62];
c_spec = [0.82, 0.30, 0.11];
c_err = [0.20, 0.20, 0.20];
lw_main = 2.1;
lw_err = 1.6;

err_max = 0;
for j = 1:4
    err_max = max(err_max, max(abs(center_d{j} - center_s{j})));
    err_max = max(err_max, max(abs(diag_d{j} - diag_s{j})));
end
if err_max <= 0
    err_ylim = 1e-12;
else
    err_ylim = 10^(ceil(log10(err_max)));
    err_ylim = max(err_ylim, 1e-14);
end

% -------- Figure 1: Direct vs Spectral --------
fig1 = figure('Color','w','Units','centimeters','Position',[2 2 24 10.8]);
tiledlayout(2,4, 'Padding', 'compact', 'TileSpacing', 'compact');

for j = 1:4
    ax = nexttile;
    h1 = plot(ax, xn, center_d{j}, '-', 'Color', c_direct, 'LineWidth', lw_main); hold(ax, 'on');
    h2 = plot(ax, xn, center_s{j}, '--', 'Color', c_spec, 'LineWidth', lw_main);
    grid(ax, 'on'); grid(ax, 'minor');
    xlim(ax, xwin_n);
    title(ax, labels{j}, 'FontName', 'Times New Roman', 'FontSize', 10, 'FontWeight', 'normal');
    if j == 1
        ylabel(ax, 'Centerline \eta (m)', 'FontName', 'Times New Roman', 'FontSize', 10);
        legend(ax, [h1, h2], {'Direct', 'Spectral'}, 'Location', 'northwest', ...
            'FontName', 'Times New Roman', 'FontSize', 8, 'Box', 'off');
        yl = ylim(ax); d = max(eps, yl(2)-yl(1)); ylim(ax, [yl(1)-0.10*d, yl(2)+0.22*d]);
    else
        yl = ylim(ax); d = max(eps, yl(2)-yl(1)); ylim(ax, [yl(1)-0.08*d, yl(2)+0.12*d]);
    end
    set(ax, 'FontName', 'Times New Roman', 'FontSize', 9, 'LineWidth', 0.8, 'Box', 'on');
    xlabel(ax, '(x-x_{peak})/\lambda_p', 'FontName', 'Times New Roman', 'FontSize', 10);
end

for j = 1:4
    ax = nexttile;
    h1 = plot(ax, sn, diag_d{j}, '-', 'Color', c_direct, 'LineWidth', lw_main); hold(ax, 'on');
    h2 = plot(ax, sn, diag_s{j}, '--', 'Color', c_spec, 'LineWidth', lw_main);
    grid(ax, 'on'); grid(ax, 'minor');
    xlim(ax, swin_n);
    if j == 1
        ylabel(ax, 'Diagonal \eta (m)', 'FontName', 'Times New Roman', 'FontSize', 10);
        legend(ax, [h1, h2], {'Direct', 'Spectral'}, 'Location', 'northwest', ...
            'FontName', 'Times New Roman', 'FontSize', 8, 'Box', 'off');
        yl = ylim(ax); d = max(eps, yl(2)-yl(1)); ylim(ax, [yl(1)-0.10*d, yl(2)+0.22*d]);
    else
        yl = ylim(ax); d = max(eps, yl(2)-yl(1)); ylim(ax, [yl(1)-0.08*d, yl(2)+0.12*d]);
    end
    set(ax, 'FontName', 'Times New Roman', 'FontSize', 9, 'LineWidth', 0.8, 'Box', 'on');
    xlabel(ax, '(s-s_{peak})/\lambda_p', 'FontName', 'Times New Roman', 'FontSize', 10);
end

out_cmp = fullfile(outDir, 'mf12_eta_wavegroup_lines_comparison_r3c05_preview_n60.png');
hide_axes_toolbar(fig1);
exportgraphics(fig1, out_cmp, 'Resolution', 600);
fprintf('Saved: %s\n', out_cmp);

% -------- Figure 2: Error-only --------
fig2 = figure('Color','w','Units','centimeters','Position',[2 2 24 10.8]);
tiledlayout(2,4, 'Padding', 'compact', 'TileSpacing', 'compact');

for j = 1:4
    ax = nexttile;
    e = center_d{j} - center_s{j};
    plot(ax, xn, e, '-', 'Color', c_err, 'LineWidth', lw_err); hold(ax, 'on');
    yline(ax, 0, ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.0);
    grid(ax, 'on'); grid(ax, 'minor');
    xlim(ax, xwin_n); ylim(ax, [-err_ylim, err_ylim]);
    title(ax, labels{j}, 'FontName', 'Times New Roman', 'FontSize', 10, 'FontWeight', 'normal');
    if j == 1
        ylabel(ax, 'Centerline error \Delta\eta (m)', 'FontName', 'Times New Roman', 'FontSize', 10);
    end
    set(ax, 'FontName', 'Times New Roman', 'FontSize', 9, 'LineWidth', 0.8, 'Box', 'on');
    xlabel(ax, '(x-x_{peak})/\lambda_p', 'FontName', 'Times New Roman', 'FontSize', 10);
    text(ax, 0.97, 0.90, sprintf('max=%.1e', max(abs(e))), 'Units', 'normalized', ...
        'HorizontalAlignment', 'right', 'FontName', 'Times New Roman', 'FontSize', 8, 'BackgroundColor', 'w');
end

for j = 1:4
    ax = nexttile;
    e = diag_d{j} - diag_s{j};
    plot(ax, sn, e, '-', 'Color', c_err, 'LineWidth', lw_err); hold(ax, 'on');
    yline(ax, 0, ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.0);
    grid(ax, 'on'); grid(ax, 'minor');
    xlim(ax, swin_n); ylim(ax, [-err_ylim, err_ylim]);
    if j == 1
        ylabel(ax, 'Diagonal error \Delta\eta (m)', 'FontName', 'Times New Roman', 'FontSize', 10);
    end
    set(ax, 'FontName', 'Times New Roman', 'FontSize', 9, 'LineWidth', 0.8, 'Box', 'on');
    xlabel(ax, '(s-s_{peak})/\lambda_p', 'FontName', 'Times New Roman', 'FontSize', 10);
    text(ax, 0.97, 0.90, sprintf('max=%.1e', max(abs(e))), 'Units', 'normalized', ...
        'HorizontalAlignment', 'right', 'FontName', 'Times New Roman', 'FontSize', 8, 'BackgroundColor', 'w');
end

out_err = fullfile(outDir, 'mf12_eta_wavegroup_lines_error_r3c05_preview_n60.png');
hide_axes_toolbar(fig2);
exportgraphics(fig2, out_err, 'Resolution', 600);
fprintf('Saved: %s\n', out_err);

% -------- Figure 3: Response-only, globally normalised error maps --------
% A global component scale avoids undefined pointwise relative errors where a
% component crosses zero. The plotted quantity is log10(|direct-spectral| /
% max_{x,y}|direct|) for each component.
eta_d_fields = {eta1_d, eta2sup_d, eta2sub_d, eta3_d};
eta_s_fields = {eta1_s, eta2sup_s, eta2sub_s, eta3_s};
eta_total_d = eta1_d + eta2sup_d + eta2sub_d + eta3_d;
[~, peak_idx] = max(abs(eta_total_d(:)));
[peak_iy, peak_ix] = ind2sub(size(eta_total_d), peak_idx);
x_map = (x - x(peak_ix)) / lambda_p;
y_map = (y - y(peak_iy)) / lambda_p;
rel_floor = 1e-16;
rel_clim = [-16, -12];

fig3 = figure('Color','w','Units','centimeters','Position',[2 2 24 6.4]);
tl = tiledlayout(fig3, 1, 4, 'Padding', 'compact', 'TileSpacing', 'compact');
colormap(fig3, parula(256));
for j = 1:4
    ax = nexttile(tl);
    ref_scale = max(abs(eta_d_fields{j}(:)));
    rel_err = abs(eta_d_fields{j} - eta_s_fields{j}) / max(ref_scale, realmin('double'));
    imagesc(ax, x_map, y_map, log10(max(rel_err, rel_floor)));
    axis(ax, 'image'); set(ax, 'YDir', 'normal'); clim(ax, rel_clim);
    title(ax, labels{j}, 'FontName', 'Times New Roman', 'FontSize', 10, 'FontWeight', 'normal');
    xlabel(ax, '(x-x_{peak})/\lambda_p', 'FontName', 'Times New Roman', 'FontSize', 9);
    if j == 1
        ylabel(ax, '(y-y_{peak})/\lambda_p', 'FontName', 'Times New Roman', 'FontSize', 9);
    end
    set(ax, 'FontName', 'Times New Roman', 'FontSize', 8, 'LineWidth', 0.8, 'Box', 'on');
end
cb = colorbar;
cb.Layout.Tile = 'east';
cb.Label.String = 'log_{10}(|\eta_{direct}-\eta_{spectral}| / max|\eta_{direct}|)';
cb.Label.FontName = 'Times New Roman'; cb.Label.FontSize = 9;
sgtitle(tl, 'Response-only surface-elevation error maps (60-component preview)', ...
    'FontName', 'Times New Roman', 'FontSize', 11, 'FontWeight', 'normal');
out_rel = fullfile(outDir, 'mf12_eta_relative_error_maps_r3c06_preview_n60.png');
hide_axes_toolbar(fig3);
exportgraphics(fig3, out_rel, 'Resolution', 600);
fprintf('Saved: %s\n', out_rel);

function eta = eta_component_direct(component, coeffs, X, Y, t)
    eta = zeros(size(X));
    N = coeffs.N;
    switch component
        case 'first'
            for n = 1:N
                th = coeffs.omega(n)*t - coeffs.kx(n)*X - coeffs.ky(n)*Y;
                eta = eta + coeffs.a(n)*cos(th) + coeffs.b(n)*sin(th);
            end

        case 'second_super'
            for n = 1:N
                th = coeffs.omega(n)*t - coeffs.kx(n)*X - coeffs.ky(n)*Y;
                eta = eta + coeffs.G_2(n) * (coeffs.A_2(n)*cos(2*th) + coeffs.B_2(n)*sin(2*th));
            end
            cnm = 0;
            for n = 1:N
                for m = n+1:N
                    for pm = [1 -1]
                        cnm = cnm + 1;
                        if pm ~= 1, continue; end
                        thn = coeffs.omega(n)*t - coeffs.kx(n)*X - coeffs.ky(n)*Y;
                        thm = coeffs.omega(m)*t - coeffs.kx(m)*X - coeffs.ky(m)*Y;
                        th = thn + pm*thm;
                        eta = eta + coeffs.G_npm(cnm) * (coeffs.A_npm(cnm)*cos(th) + coeffs.B_npm(cnm)*sin(th));
                    end
                end
            end

        case 'second_sub'
            cnm = 0;
            for n = 1:N
                for m = n+1:N
                    for pm = [1 -1]
                        cnm = cnm + 1;
                        if pm ~= -1, continue; end
                        thn = coeffs.omega(n)*t - coeffs.kx(n)*X - coeffs.ky(n)*Y;
                        thm = coeffs.omega(m)*t - coeffs.kx(m)*X - coeffs.ky(m)*Y;
                        th = thn + pm*thm;
                        eta = eta + coeffs.G_npm(cnm) * (coeffs.A_npm(cnm)*cos(th) + coeffs.B_npm(cnm)*sin(th));
                    end
                end
            end

        case 'third_super'
            for n = 1:N
                th = coeffs.omega(n)*t - coeffs.kx(n)*X - coeffs.ky(n)*Y;
                eta = eta + coeffs.G_3(n) * (coeffs.A_3(n)*cos(3*th) + coeffs.B_3(n)*sin(3*th));
            end
            cnm = 0;
            for n = 1:N
                for m = n+1:N
                    for pm = [1 -1]
                        cnm = cnm + 1;
                        if pm ~= 1, continue; end
                        thn = coeffs.omega(n)*t - coeffs.kx(n)*X - coeffs.ky(n)*Y;
                        thm = coeffs.omega(m)*t - coeffs.kx(m)*X - coeffs.ky(m)*Y;
                        th1 = thn + 2*thm;
                        th2 = 2*thn + thm;
                        eta = eta + coeffs.G_np2m(cnm) * (coeffs.A_np2m(cnm)*cos(th1) + coeffs.B_np2m(cnm)*sin(th1));
                        eta = eta + coeffs.G_2npm(cnm) * (coeffs.A_2npm(cnm)*cos(th2) + coeffs.B_2npm(cnm)*sin(th2));
                    end
                end
            end
            c3 = 0;
            for n = 1:N
                for m = n+1:N
                    for pmm = [1 -1]
                        for p = m+1:N
                            for pmp = [1 -1]
                                c3 = c3 + 1;
                                if ~(pmm == 1 && pmp == 1), continue; end
                                thn = coeffs.omega(n)*t - coeffs.kx(n)*X - coeffs.ky(n)*Y;
                                thm = coeffs.omega(m)*t - coeffs.kx(m)*X - coeffs.ky(m)*Y;
                                thp = coeffs.omega(p)*t - coeffs.kx(p)*X - coeffs.ky(p)*Y;
                                th = thn + thm + thp;
                                eta = eta + 2*coeffs.G_npmpp(c3) * (coeffs.A_npmpp(c3)*cos(th) + coeffs.B_npmpp(c3)*sin(th));
                            end
                        end
                    end
                end
            end

        otherwise
            error('Unknown component: %s', component);
    end
end

function eta = eta_component_spectral(component, coeffs, Lx, Ly, Nx, Ny, t)
    dkx = 2*pi/Lx;
    dky = 2*pi/Ly;
    spec_eta = complex(zeros(Ny, Nx));
    N = coeffs.N;

    switch component
        case 'first'
            Z = (coeffs.a(:) + 1i*coeffs.b(:)) .* exp(-1i * coeffs.omega(:) * t);
            spec_eta = deposit(spec_eta, coeffs.kx(:), coeffs.ky(:), Z, dkx, dky, Nx, Ny);

        case 'second_super'
            Z2 = (coeffs.A_2(:) + 1i*coeffs.B_2(:)) .* exp(-1i * (2*coeffs.omega(:)) * t);
            spec_eta = deposit(spec_eta, 2*coeffs.kx(:), 2*coeffs.ky(:), Z2 .* coeffs.G_2(:), dkx, dky, Nx, Ny);
            cnm = 0;
            for n = 1:N
                for m = n+1:N
                    for pm = [1 -1]
                        cnm = cnm + 1;
                        if pm ~= 1, continue; end
                        kx_eff = coeffs.kx(n) + pm*coeffs.kx(m);
                        ky_eff = coeffs.ky(n) + pm*coeffs.ky(m);
                        om_eff = coeffs.omega(n) + pm*coeffs.omega(m);
                        Z = (coeffs.A_npm(cnm) + 1i*coeffs.B_npm(cnm)) * exp(-1i * om_eff * t);
                        spec_eta = deposit(spec_eta, kx_eff, ky_eff, Z * coeffs.G_npm(cnm), dkx, dky, Nx, Ny);
                    end
                end
            end

        case 'second_sub'
            cnm = 0;
            for n = 1:N
                for m = n+1:N
                    for pm = [1 -1]
                        cnm = cnm + 1;
                        if pm ~= -1, continue; end
                        kx_eff = coeffs.kx(n) + pm*coeffs.kx(m);
                        ky_eff = coeffs.ky(n) + pm*coeffs.ky(m);
                        om_eff = coeffs.omega(n) + pm*coeffs.omega(m);
                        Z = (coeffs.A_npm(cnm) + 1i*coeffs.B_npm(cnm)) * exp(-1i * om_eff * t);
                        spec_eta = deposit(spec_eta, kx_eff, ky_eff, Z * coeffs.G_npm(cnm), dkx, dky, Nx, Ny);
                    end
                end
            end

        case 'third_super'
            Z3 = (coeffs.A_3(:) + 1i*coeffs.B_3(:)) .* exp(-1i * (3*coeffs.omega(:)) * t);
            spec_eta = deposit(spec_eta, 3*coeffs.kx(:), 3*coeffs.ky(:), Z3 .* coeffs.G_3(:), dkx, dky, Nx, Ny);
            cnm = 0;
            for n = 1:N
                for m = n+1:N
                    for pm = [1 -1]
                        cnm = cnm + 1;
                        if pm ~= 1, continue; end
                        om_np2m = coeffs.omega(n) + 2*coeffs.omega(m);
                        kx_np2m = coeffs.kx(n) + 2*coeffs.kx(m);
                        ky_np2m = coeffs.ky(n) + 2*coeffs.ky(m);
                        Znp2m = (coeffs.A_np2m(cnm) + 1i*coeffs.B_np2m(cnm)) * exp(-1i * om_np2m * t);
                        spec_eta = deposit(spec_eta, kx_np2m, ky_np2m, Znp2m * coeffs.G_np2m(cnm), dkx, dky, Nx, Ny);

                        om_2npm = 2*coeffs.omega(n) + coeffs.omega(m);
                        kx_2npm = 2*coeffs.kx(n) + coeffs.kx(m);
                        ky_2npm = 2*coeffs.ky(n) + coeffs.ky(m);
                        Z2npm = (coeffs.A_2npm(cnm) + 1i*coeffs.B_2npm(cnm)) * exp(-1i * om_2npm * t);
                        spec_eta = deposit(spec_eta, kx_2npm, ky_2npm, Z2npm * coeffs.G_2npm(cnm), dkx, dky, Nx, Ny);
                    end
                end
            end
            c3 = 0;
            for n = 1:N
                for m = n+1:N
                    for pmm = [1 -1]
                        for p = m+1:N
                            for pmp = [1 -1]
                                c3 = c3 + 1;
                                if ~(pmm == 1 && pmp == 1), continue; end
                                om = coeffs.omega(n) + coeffs.omega(m) + coeffs.omega(p);
                                kx_eff = coeffs.kx(n) + coeffs.kx(m) + coeffs.kx(p);
                                ky_eff = coeffs.ky(n) + coeffs.ky(m) + coeffs.ky(p);
                                Z = 2*(coeffs.A_npmpp(c3) + 1i*coeffs.B_npmpp(c3)) * exp(-1i * om * t);
                                spec_eta = deposit(spec_eta, kx_eff, ky_eff, Z * coeffs.G_npmpp(c3), dkx, dky, Nx, Ny);
                            end
                        end
                    end
                end
            end

        otherwise
            error('Unknown component: %s', component);
    end

    eta = real(ifft2(spec_eta)) * (Nx * Ny);
end

function spec = deposit(spec, kx_in, ky_in, values, dkx, dky, Nx, Ny)
    ux = (kx_in(:) / dkx);
    uy = (ky_in(:) / dky);
    vals = values(:);

    valid = isfinite(ux) & isfinite(uy) & isfinite(vals);
    ux = ux(valid); uy = uy(valid); vals = vals(valid);
    if isempty(vals), return; end

    ix0 = floor(ux); iy0 = floor(uy);
    fx = ux - ix0; fy = uy - iy0;
    tol = 1e-12;
    fx(abs(fx) < tol) = 0; fy(abs(fy) < tol) = 0;
    fx(abs(fx-1) < tol) = 1; fy(abs(fy-1) < tol) = 1;

    ix1 = ix0 + 1; iy1 = iy0 + 1;
    idx_x00 = mod(ix0, Nx) + 1; idx_y00 = mod(iy0, Ny) + 1;
    idx_x10 = mod(ix1, Nx) + 1; idx_y10 = idx_y00;
    idx_x01 = idx_x00;          idx_y01 = mod(iy1, Ny) + 1;
    idx_x11 = idx_x10;          idx_y11 = idx_y01;

    w00 = (1-fx).*(1-fy);
    w10 = fx.*(1-fy);
    w01 = (1-fx).*fy;
    w11 = fx.*fy;

    idx_x = [idx_x00; idx_x10; idx_x01; idx_x11];
    idx_y = [idx_y00; idx_y10; idx_y01; idx_y11];
    vals4 = [vals.*w00; vals.*w10; vals.*w01; vals.*w11];
    nz = abs(vals4) > 0;
    idx_x = idx_x(nz); idx_y = idx_y(nz); vals4 = vals4(nz);
    if isempty(vals4), return; end

    addv = accumarray([idx_y, idx_x], vals4, [Ny, Nx]);
    spec = spec + addv;
end

function D = gaussian_spreading(theta, spread_angle_deg)
    sigma = deg2rad(spread_angle_deg);
    theta_wrapped = angle(exp(1i * theta));
    D = exp(-0.5 * (theta_wrapped ./ sigma).^2);
end

function env = local_envelope(sig)
    sig = sig(:).';
    valid = isfinite(sig);
    if ~any(valid)
        env = zeros(size(sig));
        return;
    end
    if any(~valid)
        idx = 1:numel(sig);
        sig(~valid) = interp1(idx(valid), sig(valid), idx(~valid), 'linear', 'extrap');
    end
    env = abs(hilbert(sig));
end

function hide_axes_toolbar(fig)
    ax_all = findall(fig, 'Type', 'axes');
    for ax = ax_all(:).'
        if isprop(ax, 'Toolbar')
            ax.Toolbar.Visible = 'off';
        end
    end
end
