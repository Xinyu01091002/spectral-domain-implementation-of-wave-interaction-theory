function run_ow3d_phase_gate_smoke(caseOverrides)
%RUN_OW3D_PHASE_GATE_SMOKE First OW3D four-phase/FFT validation gate.
%   Reads one low-steepness four-phase case at the nominal t=0 snapshot,
%   removes the two OW3D ghost points and the repeated periodic endpoint,
%   separates phase sectors 1--3 plus the phase-invariant sector, checks
%   exact four-case recomposition, and exports waveforms, spectra, and CSV
%   diagnostics. No C31 inverse is used. Optional hard cutoffs are exported
%   as separate diagnostics and never overwrite the unfiltered sectors.

close all;

if nargin < 1
    caseOverrides = struct();
end
cfg = local_config(caseOverrides);
ensure_dir(cfg.output_dir);
log_path = fullfile(cfg.output_dir, 'run.log');
if isfile(log_path)
    delete(log_path);
end
diary(log_path);
cleanup_diary = onCleanup(@() diary('off'));

fprintf('OW3D four-phase smoke gate\n');
fprintf('Data root: %s\n', cfg.data_root);
fprintf('Case: Alpha=%.1f Akp=%.3f kd=%.1f step=%05d\n', ...
    cfg.alpha, cfg.akp, cfg.kd, cfg.step);

[x, eta_phase, phi_phase, read_info, input_files] = read_four_phase(cfg);
N = numel(x);
dx = mean(diff(x));
Lx = N * dx;
dk = 2*pi/Lx;
k = (0:(N/2)).' * dk;

assert(N == 8192, 'ow3d_gate:fftCount', ...
    'Expected 8192 unique periodic samples, got %d.', N);
assert(max(abs(diff(x) - dx)) <= 64*eps(max(abs(x))), ...
    'ow3d_gate:nonuniformGrid', 'The cropped OW3D x grid is not uniform.');
assert(abs((x(end) + dx) - Lx) <= 64*eps(Lx), ...
    'ow3d_gate:periodMismatch', 'The unique grid does not close at Lx.');

eta_k0 = mean(eta_phase, 1);
phi_k0 = mean(phi_phase, 1);
[eta_phase_gate, eta_nyquist] = remove_nyquist(eta_phase-eta_k0);
[phi_phase_gate, phi_nyquist] = remove_nyquist(phi_phase-phi_k0);

eta_sector_raw = separate_four_phase(eta_phase);
phi_sector_raw = separate_four_phase(phi_phase);
eta_reconstructed_raw = recompose_four_phase(eta_sector_raw, cfg.phase_deg);
phi_reconstructed_raw = recompose_four_phase(phi_sector_raw, cfg.phase_deg);

eta_sector = separate_four_phase(eta_phase_gate);
phi_sector = separate_four_phase(phi_phase_gate);
eta_reconstructed = recompose_four_phase(eta_sector, cfg.phase_deg);
phi_reconstructed = recompose_four_phase(phi_sector, cfg.phase_deg);

eta_exact = exact_phase_dft_recomposition(eta_phase, cfg.phase_deg);
phi_exact = exact_phase_dft_recomposition(phi_phase, cfg.phase_deg);
recomposition_raw = [error_rows("hilbert_raw_with_nyquist", "eta", ...
    eta_phase, eta_reconstructed_raw, cfg.phase_deg); ...
    error_rows("hilbert_raw_with_nyquist", "phiS", ...
    phi_phase, phi_reconstructed_raw, cfg.phase_deg)];
recomposition_gate = [error_rows("hilbert_k0_nyquist_removed", "eta", ...
    eta_phase_gate, eta_reconstructed, cfg.phase_deg); ...
    error_rows("hilbert_k0_nyquist_removed", "phiS", ...
    phi_phase_gate, phi_reconstructed, cfg.phase_deg)];
recomposition_exact = [error_rows("exact_phase_dft_raw", "eta", ...
    eta_phase, eta_exact, cfg.phase_deg); ...
    error_rows("exact_phase_dft_raw", "phiS", ...
    phi_phase, phi_exact, cfg.phase_deg)];
recomposition = [recomposition_raw; recomposition_gate; recomposition_exact];
writetable(recomposition, fullfile(cfg.output_dir, 'phase_recomposition_metrics.csv'));

nyquist_metrics = nyquist_rows(eta_nyquist, phi_nyquist, cfg.phase_deg, dk, N);
writetable(nyquist_metrics, fullfile(cfg.output_dir, 'nyquist_metrics.csv'));
k0_metrics = k0_rows(eta_k0, phi_k0, cfg.phase_deg);
writetable(k0_metrics, fullfile(cfg.output_dir, 'k0_metrics.csv'));

[eta_fft, eta_amplitude] = positive_spectrum(eta_sector);
[phi_fft, phi_amplitude] = positive_spectrum(phi_sector);
[eta_hard_cutoff, hard_cutoff_metrics] = apply_eta_hard_cutoffs( ...
    eta_sector(:, 1:3), dk, cfg);
[eta_hard_cutoff_fft, eta_hard_cutoff_amplitude] = ...
    positive_spectrum(eta_hard_cutoff);
writetable(hard_cutoff_metrics, fullfile(cfg.output_dir, ...
    'eta_hard_cutoff_metrics.csv'));
support_mask = k >= cfg.input_k_range(1) - 0.25*dk & ...
    k <= cfg.input_k_range(2) + 0.25*dk;
support_indices = find(support_mask & k > 0);
assert(numel(support_indices) == cfg.expected_support_count, ...
    'ow3d_gate:supportCount', ...
    'Expected %d initialization bins but found %d.', ...
    cfg.expected_support_count, numel(support_indices));
support_first_k = k(support_indices(1));
support_last_k = k(support_indices(end));
support_bounds = [support_first_k-dk/2, support_last_k+dk/2];

spectrum_table = build_spectrum_table(k, cfg.kp, eta_fft, ...
    eta_amplitude, phi_fft, phi_amplitude, support_mask);
writetable(spectrum_table, fullfile(cfg.output_dir, 'sector_spectra.csv'));
hard_cutoff_spectrum_table = build_hard_cutoff_spectrum_table( ...
    k, cfg.kp, eta_fft(:, 1:3), eta_amplitude(:, 1:3), ...
    eta_hard_cutoff_fft, eta_hard_cutoff_amplitude);
writetable(hard_cutoff_spectrum_table, fullfile(cfg.output_dir, ...
    'eta_hard_cutoff_spectra.csv'));

sector_metrics = [sector_rows("eta", eta_sector, eta_fft, ...
    eta_amplitude, k); sector_rows("phiS", phi_sector, phi_fft, ...
    phi_amplitude, k)];
writetable(sector_metrics, fullfile(cfg.output_dir, 'sector_metrics.csv'));

t_relative = cfg.t_init + cfg.step * cfg.dt;
summary = table(cfg.alpha, cfg.akp, cfg.kd, cfg.kp, cfg.h, cfg.Tp, ...
    cfg.step, cfg.dt, t_relative, read_info.raw_nx, ...
    read_info.physical_nx_with_endpoint, N, dx, Lx, dk, ...
    support_first_k, support_last_k, support_bounds(1), support_bounds(2), ...
    numel(support_indices), max(recomposition_raw.relativeL2), ...
    max(recomposition_raw.relativeLinf), ...
    max(recomposition_gate.relativeL2), ...
    max(recomposition_gate.relativeLinf), ...
    max(abs(eta_k0)), max(abs(phi_k0)), ...
    max(abs(eta_nyquist)), max(abs(phi_nyquist)), ...
    'VariableNames', {'Alpha','Akp','kd','kp','h','Tp','step','dt', ...
    'tRelativeFocus','rawNx','physicalNxWithEndpoint','fftNx','dx','Lx', ...
    'dk','supportFirstK','supportLastK','supportLowerBound', ...
    'supportUpperBound','supportBinCount','maxRawHilbertRecompositionRelativeL2', ...
    'maxRawHilbertRecompositionRelativeLinf', ...
    'maxGateRecompositionRelativeL2','maxGateRecompositionRelativeLinf', ...
    'maxEtaK0Coefficient','maxPhiK0Coefficient', ...
    'maxEtaNyquistCoefficient','maxPhiNyquistCoefficient'});
writetable(summary, fullfile(cfg.output_dir, 'phase_gate_summary.csv'));

manifest = table(string(input_files(:)), ...
    repmat(cfg.step, numel(input_files), 1), ...
    'VariableNames', {'inputFile','step'});
writetable(manifest, fullfile(cfg.output_dir, 'input_manifest.csv'));

plot_raw_waveforms(x, eta_phase, phi_phase, cfg);
plot_sector_waveforms(x, eta_sector, phi_sector, cfg);
plot_sector_spectra(k, eta_amplitude, phi_amplitude, support_bounds, cfg);
plot_eta_hard_cutoff_waveforms(x, eta_sector(:, 1:3), ...
    eta_hard_cutoff, cfg);
plot_eta_hard_cutoff_spectra(k, eta_amplitude(:, 1:3), ...
    eta_hard_cutoff_amplitude, cfg);
plot_recomposition_residuals(x, eta_phase, eta_reconstructed_raw, ...
    phi_phase, phi_reconstructed_raw, cfg, ...
    'raw_with_nyquist', 'Raw Hilbert recomposition (Nyquist retained)');
plot_recomposition_residuals(x, eta_phase_gate, eta_reconstructed, ...
    phi_phase_gate, phi_reconstructed, cfg, ...
    'k0_nyquist_removed', 'Hilbert gate after isolated K=0 and Nyquist removal');

fprintf('Raw Nx=%d; physical including endpoint=%d; FFT Nx=%d\n', ...
    read_info.raw_nx, read_info.physical_nx_with_endpoint, N);
fprintf('dx=%.15g m, Lx=%.15g m, dk=%.15g 1/m\n', dx, Lx, dk);
fprintf('Nominal t/Tp relative to focus: %.9g\n', t_relative/cfg.Tp);
fprintf('Initialization support: %d bins, [%.9g, %.9g] 1/m\n', ...
    numel(support_indices), support_first_k, support_last_k);
fprintf('Max raw Hilbert recomposition relative L2: %.3e\n', ...
    max(recomposition_raw.relativeL2));
fprintf('Max gate recomposition relative L2 after K=0/Nyquist removal: %.3e\n', ...
    max(recomposition_gate.relativeL2));
fprintf('Max eta/phi K=0 coefficients: %.3e / %.3e\n', ...
    max(abs(eta_k0)), max(abs(phi_k0)));
fprintf('Max eta/phi Nyquist coefficients: %.3e / %.3e\n', ...
    max(abs(eta_nyquist)), max(abs(phi_nyquist)));
for sector_index = 1:2
    fprintf('eta phase-%d hard cutoff at |k|/kp=%.1f removes relative L2 %.3e\n', ...
        sector_index, cfg.eta_hard_cutoff_kp(sector_index), ...
        hard_cutoff_metrics.relativeL2Removed(sector_index));
end
fprintf('Outputs: %s\n', cfg.output_dir);
end

function cfg = local_config(caseOverrides)
here = fileparts(mfilename('fullpath'));
cfg.data_root = ['C:\Research\Creamer_derivation\matlab\', ...
    'quasi_linear_terms\ow3d_highsteepness'];
cfg.output_dir = fullfile(here, 'outputs', ...
    'smoke_alpha1_akp010_kd1_step01200');
cfg.phase_deg = [0, 90, 180, 270];
cfg.alpha = 1.0;
cfg.akp = 0.10;
cfg.kd = 1.0;
cfg.step = 1200;
cfg.kp = 0.02790;
cfg.h = 35.8423;
cfg.Tp = 13.761997;
cfg.t_init = -550.479884;
cfg.dt = cfg.Tp/30;
cfg.design_focus_x = 11530.433252;
cfg.input_k_range = [0.007628, 0.085270];
cfg.expected_support_count = 286;
cfg.waveform_half_width_lambda = 5;
cfg.spectrum_max_kp = 10;
cfg.spectrum_log_relative_floor = 1e-5;
cfg.eta_hard_cutoff_kp = [4, 5, Inf];
overrideNames = fieldnames(caseOverrides);
for overrideIndex = 1:numel(overrideNames)
    cfg.(overrideNames{overrideIndex}) = ...
        caseOverrides.(overrideNames{overrideIndex});
end
end

function [x, eta_phase, phi_phase, info, input_files] = read_four_phase(cfg)
eta_phase = [];
phi_phase = [];
input_files = strings(numel(cfg.phase_deg), 1);
reference_x = [];
for phase_index = 1:numel(cfg.phase_deg)
    phase = cfg.phase_deg(phase_index);
    case_dir = sprintf( ...
        'T_init-40_Tp_Alpha_%.1f_Akp_%03d_kd%.1f_phi_%d_vwa45', ...
        cfg.alpha, round(100*cfg.akp), cfg.kd, phase);
    bin_path = fullfile(cfg.data_root, case_dir, ...
        sprintf('EP_%05d.bin', cfg.step));
    assert(isfile(bin_path), 'ow3d_gate:missingInput', ...
        'Missing OW3D input: %s', bin_path);
    [x_raw, eta_raw, phi_raw, raw_info] = read_ow3d_bin_1d(bin_path);

    % Raw record: left ghost, physical grid including repeated endpoint,
    % right ghost. Unique periodic FFT samples are raw indices 2:end-2.
    unique_indices = 2:(numel(x_raw)-2);
    x_this = x_raw(unique_indices);
    eta_this = eta_raw(unique_indices);
    phi_this = phi_raw(unique_indices);
    assert(abs(x_raw(1) - (x_raw(2)-raw_info.dx)) < 1e-10, ...
        'ow3d_gate:leftGhost', 'Unexpected left ghost coordinate.');
    assert(abs(x_raw(end) - (x_raw(end-1)+raw_info.dx)) < 1e-10, ...
        'ow3d_gate:rightGhost', 'Unexpected right ghost coordinate.');
    assert(abs(x_raw(end-1) - (x_this(end)+raw_info.dx)) < 1e-10, ...
        'ow3d_gate:repeatedEndpoint', ...
        'The physical repeated endpoint was not identified correctly.');
    if isempty(reference_x)
        reference_x = x_this;
        info = raw_info;
        info.physical_nx_with_endpoint = raw_info.raw_nx - 2;
    else
        assert(max(abs(x_this-reference_x)) < 1e-12, ...
            'ow3d_gate:phaseGridMismatch', ...
            'Four phase cases do not share the same x grid.');
    end
    eta_phase(:, phase_index) = eta_this(:); %#ok<AGROW>
    phi_phase(:, phase_index) = phi_this(:); %#ok<AGROW>
    input_files(phase_index) = string(bin_path);
end
x = reference_x(:);
end

function [x, eta, phiS, info] = read_ow3d_bin_1d(path)
fid = fopen(path, 'r', 'ieee-le');
assert(fid >= 0, 'ow3d_gate:openFailed', 'Could not open %s.', path);
cleanup_file = onCleanup(@() fclose(fid));
record_1 = fread(fid, 1, 'int32');
nx = fread(fid, 1, 'int32');
ny = fread(fid, 1, 'int32');
record_1_end = fread(fid, 1, 'int32');
assert(record_1 == record_1_end && ny == 1, ...
    'ow3d_gate:record1', 'Unexpected OW3D record-1 structure.');

record_2 = fread(fid, 1, 'int32');
x = fread(fid, [nx, ny], 'float64');
fread(fid, [nx, ny], 'float64'); % y
record_2_end = fread(fid, 1, 'int32');
assert(record_2 == record_2_end, ...
    'ow3d_gate:record2', 'Unexpected OW3D record-2 structure.');

record_3 = fread(fid, 1, 'int32');
eta = fread(fid, [nx, ny], 'float64');
phiS = fread(fid, [nx, ny], 'float64');
record_3_end = fread(fid, 1, 'int32');
assert(record_3 == record_3_end, ...
    'ow3d_gate:record3', 'Unexpected OW3D record-3 structure.');
assert(all(isfinite([x(:); eta(:); phiS(:)])), ...
    'ow3d_gate:nonfinite', 'OW3D snapshot contains a nonfinite value.');

info.raw_nx = nx;
info.raw_ny = ny;
info.dx = x(2)-x(1);
info.record_1_bytes = record_1;
info.record_2_bytes = record_2;
info.record_3_bytes = record_3;
end

function sector = separate_four_phase(phase_fields)
coef = [
    0.25  0    -0.25  0     0    -0.25  0     0.25
    0.25 -0.25  0.25 -0.25  0     0      0     0
    0.25  0    -0.25  0     0     0.25  0    -0.25
    0.25  0.25  0.25  0.25  0     0      0     0];
all_fields = [phase_fields, -imag(hilbert(phase_fields))];
sector = all_fields * coef.';
end

function phase_fields = recompose_four_phase(sector, phase_deg)
analytic_sector = hilbert(sector);
phase_fields = zeros(size(sector));
for phase_index = 1:numel(phase_deg)
    phase = deg2rad(phase_deg(phase_index));
    reconstructed = zeros(size(sector, 1), 1);
    for phase_order = 1:4
        reconstructed = reconstructed + real( ...
            analytic_sector(:, phase_order) .* ...
            exp(1i*phase_order*phase));
    end
    phase_fields(:, phase_index) = reconstructed;
end
end

function rows = error_rows(gate, variable, reference, candidate, phase_deg)
rows = table('Size', [numel(phase_deg), 7], ...
    'VariableTypes', {'string','string','double','double','double','double','double'}, ...
    'VariableNames', {'gate','variable','phaseDeg','relativeL2','relativeLinf', ...
    'absoluteL2','absoluteLinf'});
for phase_index = 1:numel(phase_deg)
    residual = candidate(:, phase_index)-reference(:, phase_index);
    rows.gate(phase_index) = gate;
    rows.variable(phase_index) = variable;
    rows.phaseDeg(phase_index) = phase_deg(phase_index);
    rows.relativeL2(phase_index) = norm(residual)/max(norm(reference(:, phase_index)), eps);
    rows.relativeLinf(phase_index) = max(abs(residual))/max(max(abs(reference(:, phase_index))), eps);
    rows.absoluteL2(phase_index) = norm(residual)/sqrt(size(reference, 1));
    rows.absoluteLinf(phase_index) = max(abs(residual));
end
end

function [clean_fields, nyquist_coefficient] = remove_nyquist(fields)
N = size(fields, 1);
coefficients = fft(fields, [], 1)/N;
nyquist_index = N/2+1;
nyquist_coefficient = coefficients(nyquist_index, :);
coefficients(nyquist_index, :) = 0;
clean_fields = real(ifft(coefficients*N, [], 1));
end

function reconstructed = exact_phase_dft_recomposition(fields, phase_deg)
phase = deg2rad(phase_deg(:));
phase_matrix = exp(1i*phase*(0:3));
phase_coefficients = fields/phase_matrix.';
reconstructed = real(phase_coefficients*phase_matrix.');
end

function rows = nyquist_rows(eta_nyquist, phi_nyquist, phase_deg, dk, N)
row_count = 2*numel(phase_deg);
rows = table('Size', [row_count, 7], ...
    'VariableTypes', {'string','double','double','double','double','double','double'}, ...
    'VariableNames', {'variable','phaseDeg','kNyquist','coefficientReal', ...
    'coefficientImag','coefficientMagnitude','oneSidedAmplitude'});
k_nyquist = (N/2)*dk;
row = 0;
for variable_index = 1:2
    if variable_index == 1
        variable = "eta";
        values = eta_nyquist;
    else
        variable = "phiS";
        values = phi_nyquist;
    end
    for phase_index = 1:numel(phase_deg)
        row = row+1;
        rows.variable(row) = variable;
        rows.phaseDeg(row) = phase_deg(phase_index);
        rows.kNyquist(row) = k_nyquist;
        rows.coefficientReal(row) = real(values(phase_index));
        rows.coefficientImag(row) = imag(values(phase_index));
        rows.coefficientMagnitude(row) = abs(values(phase_index));
        rows.oneSidedAmplitude(row) = abs(values(phase_index));
    end
end
end

function rows = k0_rows(eta_k0, phi_k0, phase_deg)
row_count = 2*numel(phase_deg);
rows = table('Size', [row_count, 5], ...
    'VariableTypes', {'string','double','double','double','double'}, ...
    'VariableNames', {'variable','phaseDeg','coefficientReal', ...
    'coefficientImag','coefficientMagnitude'});
row = 0;
for variable_index = 1:2
    if variable_index == 1
        variable = "eta";
        values = eta_k0;
    else
        variable = "phiS";
        values = phi_k0;
    end
    for phase_index = 1:numel(phase_deg)
        row = row+1;
        rows.variable(row) = variable;
        rows.phaseDeg(row) = phase_deg(phase_index);
        rows.coefficientReal(row) = real(values(phase_index));
        rows.coefficientImag(row) = imag(values(phase_index));
        rows.coefficientMagnitude(row) = abs(values(phase_index));
    end
end
end

function [complex_coefficient, amplitude] = positive_spectrum(fields)
N = size(fields, 1);
all_coefficients = fft(fields, [], 1)/N;
positive_indices = 1:(N/2+1);
complex_coefficient = all_coefficients(positive_indices, :);
amplitude = abs(complex_coefficient);
amplitude(2:end-1, :) = 2*amplitude(2:end-1, :);
end

function [filtered_fields, metrics] = apply_eta_hard_cutoffs(fields, dk, cfg)
N = size(fields, 1);
k_signed = [0:(N/2), (-N/2+1):-1].' * dk;
coefficients = fft(fields, [], 1);
filtered_coefficients = coefficients;
metrics = table('Size', [size(fields, 2), 8], ...
    'VariableTypes', {'double','double','double','double','double', ...
    'double','double','double'}, ...
    'VariableNames', {'phaseSector','cutoffKOverKp','removedFftBinCount', ...
    'relativeL2Removed','relativeLinfRemoved','rawRms','filteredRms', ...
    'maxImaginaryLeakage'});
for sector_index = 1:size(fields, 2)
    cutoff = cfg.eta_hard_cutoff_kp(sector_index);
    remove_mask = abs(k_signed)/cfg.kp > cutoff;
    filtered_coefficients(remove_mask, sector_index) = 0;
    candidate_complex = ifft(filtered_coefficients(:, sector_index), [], 1);
    candidate = real(candidate_complex);
    removed = fields(:, sector_index)-candidate;
    metrics.phaseSector(sector_index) = sector_index;
    metrics.cutoffKOverKp(sector_index) = cutoff;
    metrics.removedFftBinCount(sector_index) = nnz(remove_mask);
    metrics.relativeL2Removed(sector_index) = ...
        norm(removed)/max(norm(fields(:, sector_index)), eps);
    metrics.relativeLinfRemoved(sector_index) = ...
        max(abs(removed))/max(max(abs(fields(:, sector_index))), eps);
    metrics.rawRms(sector_index) = sqrt(mean(fields(:, sector_index).^2));
    metrics.filteredRms(sector_index) = sqrt(mean(candidate.^2));
    metrics.maxImaginaryLeakage(sector_index) = max(abs(imag(candidate_complex)));
end
filtered_fields = real(ifft(filtered_coefficients, [], 1));
end

function rows = sector_rows(variable, fields, coefficients, amplitude, k)
rows = table('Size', [4, 9], ...
    'VariableTypes', {'string','double','double','double','double','double', ...
    'double','double','double'}, ...
    'VariableNames', {'variable','phaseSector','mean','rms','linf', ...
    'k0CoefficientReal','k0CoefficientImag','peakK','peakAmplitude'});
for sector_index = 1:4
    [peak_amplitude, peak_index] = max(amplitude(2:end, sector_index));
    peak_index = peak_index+1;
    rows.variable(sector_index) = variable;
    rows.phaseSector(sector_index) = sector_index;
    rows.mean(sector_index) = mean(fields(:, sector_index));
    rows.rms(sector_index) = sqrt(mean(fields(:, sector_index).^2));
    rows.linf(sector_index) = max(abs(fields(:, sector_index)));
    rows.k0CoefficientReal(sector_index) = real(coefficients(1, sector_index));
    rows.k0CoefficientImag(sector_index) = imag(coefficients(1, sector_index));
    rows.peakK(sector_index) = k(peak_index);
    rows.peakAmplitude(sector_index) = peak_amplitude;
end
end

function t = build_spectrum_table(k, kp, eta_fft, eta_amp, phi_fft, phi_amp, support_mask)
t = table(k, k/kp, support_mask, 'VariableNames', {'k','kOverKp','inPrimarySupport'});
for sector_index = 1:4
    suffix = sprintf('%d', sector_index);
    t.(['eta' suffix 'Real']) = real(eta_fft(:, sector_index));
    t.(['eta' suffix 'Imag']) = imag(eta_fft(:, sector_index));
    t.(['eta' suffix 'Amplitude']) = eta_amp(:, sector_index);
    t.(['phi' suffix 'Real']) = real(phi_fft(:, sector_index));
    t.(['phi' suffix 'Imag']) = imag(phi_fft(:, sector_index));
    t.(['phi' suffix 'Amplitude']) = phi_amp(:, sector_index);
end
end

function t = build_hard_cutoff_spectrum_table(k, kp, raw_fft, raw_amp, filtered_fft, filtered_amp)
t = table(k, k/kp, 'VariableNames', {'k','kOverKp'});
for sector_index = 1:3
    suffix = sprintf('%d', sector_index);
    t.(['eta' suffix 'RawReal']) = real(raw_fft(:, sector_index));
    t.(['eta' suffix 'RawImag']) = imag(raw_fft(:, sector_index));
    t.(['eta' suffix 'RawAmplitude']) = raw_amp(:, sector_index);
    t.(['eta' suffix 'FilteredReal']) = real(filtered_fft(:, sector_index));
    t.(['eta' suffix 'FilteredImag']) = imag(filtered_fft(:, sector_index));
    t.(['eta' suffix 'FilteredAmplitude']) = filtered_amp(:, sector_index);
end
end

function plot_raw_waveforms(x, eta_phase, phi_phase, cfg)
lambda = 2*pi/cfg.kp;
mask = abs(x-cfg.design_focus_x) <= cfg.waveform_half_width_lambda*lambda;
x_plot = (x(mask)-cfg.design_focus_x)/lambda;
colors = lines(4);
figure('Color','w','Position',[80 80 1350 760]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile;
hold on;
for phase_index = 1:4
    plot(x_plot, eta_phase(mask, phase_index), 'LineWidth', 1.0, ...
        'Color', colors(phase_index, :));
end
grid on; box on;
ylabel('\eta (m)');
title(sprintf('Raw OW3D four-phase surface elevation at EP_%05d', cfg.step), ...
    'Interpreter', 'none');
legend(compose('%d deg', cfg.phase_deg), 'Location','best','NumColumns',4);
nexttile;
hold on;
for phase_index = 1:4
    gauge_removed = phi_phase(:, phase_index)-mean(phi_phase(:, phase_index));
    plot(x_plot, gauge_removed(mask), 'LineWidth', 1.0, ...
        'Color', colors(phase_index, :));
end
grid on; box on;
xlabel('(x-x_{focus})/\lambda_p');
ylabel('\phi^S-mean(\phi^S) (m^2/s)');
title('Raw OW3D four-phase surface potential (gauge removed for display)');
exportgraphics(gcf, fullfile(cfg.output_dir, 'raw_four_phase_waveforms.png'), 'Resolution', 220);
close(gcf);
end

function plot_sector_waveforms(x, eta_sector, phi_sector, cfg)
lambda = 2*pi/cfg.kp;
mask = abs(x-cfg.design_focus_x) <= cfg.waveform_half_width_lambda*lambda;
x_plot = (x(mask)-cfg.design_focus_x)/lambda;
figure('Color','w','Position',[80 50 1450 980]);
layout = tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
for sector_index = 1:3
    nexttile(2*sector_index-1);
    plot(x_plot, eta_sector(mask, sector_index), 'k', 'LineWidth', 1.15);
    grid on; box on;
    ylabel(sprintf('eta phase-%d (m)', sector_index));
    title(sprintf('Separated eta phase-%d sector', sector_index));
    nexttile(2*sector_index);
    plot(x_plot, phi_sector(mask, sector_index), 'Color', [0.00 0.30 0.75], 'LineWidth', 1.15);
    grid on; box on;
    ylabel(sprintf('phi^S phase-%d (m^2/s)', sector_index));
    title(sprintf('Separated phi^S phase-%d sector', sector_index));
end
xlabel(layout, '(x-x_{focus})/\lambda_p');
exportgraphics(gcf, fullfile(cfg.output_dir, 'separated_phase_sector_waveforms.png'), 'Resolution', 220);
close(gcf);
end

function plot_sector_spectra(k, eta_amplitude, phi_amplitude, support_bounds, cfg)
colors = [0.05 0.20 0.75; 0.00 0.55 0.20; 0.70 0.15 0.65];
figure('Color','w','Position',[80 80 1400 780]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
ax_eta = nexttile;
hold on;
for sector_index = 1:3
    semilogy(k/cfg.kp, max(eta_amplitude(:, sector_index), realmin), ...
        'LineWidth', 1.25, 'Color', colors(sector_index, :));
end
xline(support_bounds(1)/cfg.kp, 'k--', 'LineWidth', 0.9);
xline(support_bounds(2)/cfg.kp, 'k--', 'LineWidth', 0.9);
grid on; box on; xlim([0 cfg.spectrum_max_kp]);
ylabel('one-sided amplitude (m)');
title('Separated OW3D eta phase-sector spectra on native periodic bins');
legend('phase-1','phase-2','phase-3','primary support bounds','Location','northeast');
ax_phi = nexttile;
hold on;
for sector_index = 1:3
    semilogy(k/cfg.kp, max(phi_amplitude(:, sector_index), realmin), ...
        'LineWidth', 1.25, 'Color', colors(sector_index, :));
end
xline(support_bounds(1)/cfg.kp, 'k--', 'LineWidth', 0.9);
xline(support_bounds(2)/cfg.kp, 'k--', 'LineWidth', 0.9);
grid on; box on; xlim([0 cfg.spectrum_max_kp]);
xlabel('k/k_p'); ylabel('one-sided amplitude (m^2/s)');
title('Separated OW3D phi^S phase-sector spectra on native periodic bins');
set([ax_eta, ax_phi], 'YScale', 'linear');
exportgraphics(gcf, fullfile(cfg.output_dir, ...
    'separated_phase_sector_spectra_linear.png'), 'Resolution', 220);
set([ax_eta, ax_phi], 'YScale', 'log');
eta_max = max(eta_amplitude(:, 1:3), [], 'all');
phi_max = max(phi_amplitude(:, 1:3), [], 'all');
ylim(ax_eta, [max(eta_max*cfg.spectrum_log_relative_floor, realmin), eta_max*2]);
ylim(ax_phi, [max(phi_max*cfg.spectrum_log_relative_floor, realmin), phi_max*2]);
exportgraphics(gcf, fullfile(cfg.output_dir, ...
    'separated_phase_sector_spectra_log.png'), 'Resolution', 220);
close(gcf);
end

function plot_eta_hard_cutoff_waveforms(x, raw_fields, filtered_fields, cfg)
lambda = 2*pi/cfg.kp;
mask = abs(x-cfg.design_focus_x) <= cfg.waveform_half_width_lambda*lambda;
x_plot = (x(mask)-cfg.design_focus_x)/lambda;
colors = [0.05 0.20 0.75; 0.00 0.55 0.20];
figure('Color','w','Position',[80 80 1400 760]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
for sector_index = 1:2
    nexttile;
    plot(x_plot, raw_fields(mask, sector_index), '-', ...
        'Color', [0.68 0.68 0.68], 'LineWidth', 1.3);
    hold on;
    plot(x_plot, filtered_fields(mask, sector_index), '--', ...
        'Color', colors(sector_index, :), 'LineWidth', 1.2);
    grid on; box on;
    ylabel(sprintf('eta phase-%d (m)', sector_index));
    title(sprintf('Diagnostic hard cutoff: eta phase-%d, |k|/k_p <= %.1f', ...
        sector_index, cfg.eta_hard_cutoff_kp(sector_index)));
    legend('unfiltered baseline','hard-cutoff diagnostic','Location','best');
end
xlabel('(x-x_{focus})/\lambda_p');
exportgraphics(gcf, fullfile(cfg.output_dir, ...
    'eta_hard_cutoff_waveforms.png'), 'Resolution', 220);
close(gcf);
end

function plot_eta_hard_cutoff_spectra(k, raw_amplitude, filtered_amplitude, cfg)
colors = [0.05 0.20 0.75; 0.00 0.55 0.20];
figure('Color','w','Position',[80 80 1400 760]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
for sector_index = 1:2
    ax = nexttile;
    semilogy(k/cfg.kp, max(raw_amplitude(:, sector_index), realmin), ...
        '-', 'Color', [0.68 0.68 0.68], 'LineWidth', 1.2);
    hold on;
    retained = k/cfg.kp <= cfg.eta_hard_cutoff_kp(sector_index);
    retained_amplitude = filtered_amplitude(:, sector_index);
    retained_amplitude(~retained) = NaN;
    semilogy(k/cfg.kp, retained_amplitude, '--', ...
        'Color', colors(sector_index, :), 'LineWidth', 1.25);
    xline(cfg.eta_hard_cutoff_kp(sector_index), 'k:', 'LineWidth', 1.1);
    grid on; box on; xlim([0 cfg.spectrum_max_kp]);
    raw_max = max(raw_amplitude(:, sector_index));
    ylim(ax, [max(raw_max*cfg.spectrum_log_relative_floor, realmin), raw_max*2]);
    ylabel('one-sided amplitude (m)');
    title(sprintf('eta phase-%d spectrum: diagnostic cutoff at |k|/k_p=%.1f', ...
        sector_index, cfg.eta_hard_cutoff_kp(sector_index)));
    legend('unfiltered baseline','retained spectrum','cutoff','Location','northeast');
end
xlabel('k/k_p');
exportgraphics(gcf, fullfile(cfg.output_dir, ...
    'eta_hard_cutoff_spectra_log.png'), 'Resolution', 220);
close(gcf);
end

function plot_recomposition_residuals(x, eta_ref, eta_rec, phi_ref, phi_rec, cfg, tag, title_prefix)
lambda = 2*pi/cfg.kp;
mask = abs(x-cfg.design_focus_x) <= cfg.waveform_half_width_lambda*lambda;
x_plot = (x(mask)-cfg.design_focus_x)/lambda;
figure('Color','w','Position',[80 80 1350 760]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile;
plot(x_plot, eta_rec(mask,:)-eta_ref(mask,:), 'LineWidth', 1.0);
grid on; box on; ylabel('eta residual (m)');
title(sprintf('%s: eta residual', title_prefix));
nexttile;
plot(x_plot, phi_rec(mask,:)-phi_ref(mask,:), 'LineWidth', 1.0);
grid on; box on; xlabel('(x-x_{focus})/\lambda_p');
ylabel('phi^S residual (m^2/s)');
title(sprintf('%s: phi^S residual', title_prefix));
exportgraphics(gcf, fullfile(cfg.output_dir, ...
    sprintf('phase_recomposition_residuals_%s.png', tag)), 'Resolution', 220);
close(gcf);
end

function ensure_dir(path)
if ~isfolder(path)
    mkdir(path);
end
end
