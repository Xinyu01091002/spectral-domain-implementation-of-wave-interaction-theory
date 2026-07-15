function result = ow3d_inverse_deepwater_primary_maps_1d( ...
    y1, primaryK, Nx, dk, x, cfg)
%OW3D_INVERSE_DEEPWATER_PRIMARY_MAPS_1D Deep-water coordinate diagnostics.
%   Independently inverts (i) the analytic cubic Janssen primary map and
%   (ii) the original deep-water Creamer four-phase first-harmonic map.
%   Both inverses use only OW3D phase-1 amplitudes. The Creamer map is the
%   full lambda-flow phase-1 sector and can therefore contain fifth and
%   higher odd orders; it is not labelled as a strict cubic correction.

y1 = y1(:);
primaryK = primaryK(:);
x = x(:).';
assert(numel(y1) == numel(primaryK), ...
    'ow3d_deepwater_inverse:shape', 'y1 and primaryK must have equal length.');
assert(numel(x) == Nx, 'ow3d_deepwater_inverse:grid', ...
    'x must contain exactly Nx samples.');

janssenMap = @(c) apply_janssen_map(c, primaryK);
[result.janssen.c, result.janssen.trace, result.janssen.mapSeconds] = ...
    picard_map_inverse(janssenMap, y1, cfg.deepwater_inverse_tolerance, ...
    cfg.deepwater_inverse_max_iterations, 1, "Janssen");
[janssenMapped, janssenParts] = janssenMap(result.janssen.c);
result.janssen.residual = norm(janssenMapped-y1)/max(norm(y1), eps);
result.janssen.correctionRelativeToC = ...
    norm(janssenMapped-result.janssen.c)/max(norm(result.janssen.c), eps);
result.janssen.selfRelativeToC = ...
    norm(janssenParts.self)/max(norm(result.janssen.c), eps);
result.janssen.crossRelativeToC = ...
    norm(janssenParts.cross)/max(norm(result.janssen.c), eps);

creamerRoot = cfg.creamer_root;
assert(isfile(fullfile(creamerRoot, 'core', ...
    'directional_creamer_transform.m')) && ...
    isfile(fullfile(creamerRoot, 'unidirectional', ...
    'creamer_four_phase_separation_1d.m')), ...
    'ow3d_deepwater_inverse:missingCreamer', ...
    'Original Creamer MATLAB code was not found under %s.', creamerRoot);
addpath(fullfile(creamerRoot, 'core'));
addpath(fullfile(creamerRoot, 'unidirectional'));

flowCfg = struct('g', cfg.g, 'depth_h', inf, ...
    'kernel_model', 'deep_water_1989', 'energy_fraction', 1, ...
    'min_active_modes', 2*numel(y1), ...
    'max_active_modes', 2*numel(y1), ...
    'n_lambda_steps', cfg.creamer_n_lambda_steps, ...
    'lambda_flow_model', 'canonical_pair', ...
    'preserve_mean', false, 'verbose', false);
creamerMap = @(c) apply_creamer_map(c, primaryK, Nx, dk, x, flowCfg);
[result.creamer.c, result.creamer.trace, result.creamer.mapSeconds] = ...
    picard_map_inverse(creamerMap, y1, cfg.creamer_inverse_tolerance, ...
    cfg.creamer_inverse_max_iterations, cfg.creamer_inverse_damping, ...
    "Creamer");
[creamerMapped, creamerParts] = creamerMap(result.creamer.c);
result.creamer.residual = norm(creamerMapped-y1)/max(norm(y1), eps);
result.creamer.correctionRelativeToC = ...
    norm(creamerParts.correction)/max(norm(result.creamer.c), eps);
result.creamer.activeModesPerPhase = creamerParts.activeModesPerPhase;
result.creamer.nLambdaSteps = cfg.creamer_n_lambda_steps;
result.creamer.semanticLabel = ...
    "original_creamer_full_phase1_lambda_flow_deep_water_1989";
end

function [mapped, parts] = apply_janssen_map(c, k)
[~, ~, map] = janssen_deepwater_primary_coordinate_map_1d( ...
    real(c), imag(c), k);
mapped = map.mf12(:);
parts.self = map.self_cubic(:);
parts.cross = map.cross_cubic(:);
parts.correction = mapped-c;
end

function [mapped, parts] = apply_creamer_map(c, k, Nx, dk, x, flowCfg)
mode = round(k./dk);
assert(max(abs(k-mode.*dk)) < 2e-11 && all(mode > 0 & mode < Nx/2), ...
    'ow3d_deepwater_inverse:creamerDeposition', ...
    'Creamer parent modes must lie exactly on positive OW3D bins.');
amplitudeSpectrum = complex(zeros(Nx,1));
amplitudeSpectrum(mode+1) = c;
etaLinear = real(ifft(amplitudeSpectrum)) .* Nx;
out = creamer_four_phase_separation_1d(etaLinear.', x, flowCfg);
eta1Amplitude = 2 .* fft(out.eta1_total(:)) ./ Nx;
mapped = eta1Amplitude(mode+1);
parts.correction = mapped-c;
parts.activeModesPerPhase = out.diagnostics{1}.active_mode_count;
end

function [c, trace, totalMapSeconds] = picard_map_inverse( ...
    mapFunction, y, tolerance, maxIterations, damping, label)
c = y;
iteration = (0:maxIterations).';
residual = nan(maxIterations+1,1);
relativeUpdate = nan(maxIterations+1,1);
mapSeconds = nan(maxIterations+1,1);
totalMapSeconds = 0;
for step = 0:maxIterations
    mapClock = tic;
    [mapped, ~] = mapFunction(c);
    mapSeconds(step+1) = toc(mapClock);
    totalMapSeconds = totalMapSeconds + mapSeconds(step+1);
    residual(step+1) = norm(mapped-y)/max(norm(y),eps);
    fprintf('%s inverse iteration %d: residual %.3e, map %.3f s\n', ...
        label, step, residual(step+1), mapSeconds(step+1));
    if residual(step+1) <= tolerance
        trace = table(iteration(1:step+1), residual(1:step+1), ...
            relativeUpdate(1:step+1), mapSeconds(1:step+1), ...
            'VariableNames', {'iteration','residual','relativeUpdate', ...
            'mapSeconds'});
        return;
    end
    correction = mapped-c;
    candidate = y-correction;
    candidate = c+damping.*(candidate-c);
    relativeUpdate(step+1) = norm(candidate-c)/max(norm(c),eps);
    c = candidate;
end
error('ow3d_deepwater_inverse:picardFailure', ...
    '%s Picard failed: residual %.3e after %d iterations.', ...
    label, residual(end), maxIterations);
end
