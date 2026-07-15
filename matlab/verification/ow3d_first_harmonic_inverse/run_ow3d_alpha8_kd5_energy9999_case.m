function result = run_ow3d_alpha8_kd5_energy9999_case( ...
    akp,step,energyFraction,includeDeepwaterComparators)
%RUN_OW3D_ALPHA8_KD5_ENERGY9999_CASE Phase-1 99.99% support diagnostic.
%   The lower input edge remains at the initialized support. The upper edge
%   is the first native Fourier bin whose cumulative complete phase-1 energy
%   reaches 99.99% of the positive-bin energy below 4 kp. This operational
%   support definition makes no perturbation-order claim about the phase-1
%   tail and never uses eta22 to choose the support.

if nargin<2
    step = 1200;
end
if nargin<3
    energyFraction = 0.9999;
end
if nargin<4
    includeDeepwaterComparators = true;
end

assert(isscalar(akp) && ismember(round(100*akp),10:20), ...
    'energy9999_case:akp','akp must be one available 0.10--0.20 case.');
assert(isscalar(step) && step==round(step), ...
    'energy9999_case:step','step must be an integer OW3D snapshot index.');
assert(isscalar(energyFraction) && energyFraction>0 && energyFraction<1, ...
    'energy9999_case:fraction','energyFraction must lie strictly between 0 and 1.');
assert(isscalar(includeDeepwaterComparators) && ...
    (islogical(includeDeepwaterComparators) || ...
    ismember(includeDeepwaterComparators,[0,1])), ...
    'energy9999_case:comparators', ...
    'includeDeepwaterComparators must be scalar logical.');
here = fileparts(mfilename('fullpath'));
akpCode = round(100*akp);
energyCode = regexprep(sprintf('%.6f',energyFraction),'^0\.|0+$','');

base = base_config(here,akp,akpCode,step);
probe = base;
probe.output_dir = fullfile(here,'outputs',sprintf( ...
    'support_probe_energy%s_alpha8_akp%03d_kd5_step%05d', ...
    energyCode,akpCode,step));
probe.input_k_range = [0.007628,0.048220];
probe.expected_support_count = 150;
run_ow3d_phase_gate_smoke(probe);

spectrum = readtable(fullfile(probe.output_dir,'sector_spectra.csv'));
summary = readtable(fullfile(probe.output_dir,'phase_gate_summary.csv'));
energy = spectrum.eta1Amplitude.^2;
energyMask = spectrum.k>0 & spectrum.kOverKp<=4;
firstIndex = find(spectrum.k>=summary.supportFirstK(1)-1e-14,1,'first');
lastCutIndex = find(energyMask,1,'last');
targetEnergy = energyFraction*sum(energy(energyMask));
cumulative = cumsum(energy(firstIndex:lastCutIndex));
relativeToTotal = cumulative./sum(energy(energyMask));
relativeLast = find(relativeToTotal>=energyFraction,1,'first');
assert(~isempty(relativeLast), 'energy9999_case:fixedLowerInsufficient', ...
    ['The initialized lower edge cannot reach the requested fraction ', ...
    'of phase-1 energy. ', ...
    'Inspect the low-k sector before changing its semantics.']);
lastIndex = firstIndex+relativeLast-1;
inputCount = lastIndex-firstIndex+1;
selectedEnergyFraction = sum(energy(firstIndex:lastIndex))./ ...
    sum(energy(energyMask));
lowerOmittedEnergyFraction = sum(energy(energyMask & ...
    spectrum.k<spectrum.k(firstIndex)))./sum(energy(energyMask));
upperOmittedEnergyFraction = sum(energy(energyMask & ...
    spectrum.k>spectrum.k(lastIndex)))./sum(energy(energyMask));

finalCfg = base;
finalCfg.output_dir = fullfile(here,'outputs',sprintf( ...
    'energy%s_alpha8_akp%03d_kd5_step%05d', ...
    energyCode,akpCode,step));
finalCfg.input_k_range = [spectrum.k(firstIndex),spectrum.k(lastIndex)];
finalCfg.expected_support_count = inputCount;
finalCfg.include_deepwater_comparators = ...
    logical(includeDeepwaterComparators);
sharedPlanDir = fullfile(here,'outputs','shared_c31_plans');
if ~isfolder(sharedPlanDir), mkdir(sharedPlanDir); end
finalCfg.plan_path = fullfile(sharedPlanDir,sprintf( ...
    'c31_kernel_plan_n%d_kd5.mat',inputCount));

run_ow3d_phase_gate_smoke(finalCfg);
selection = table(akp,energyFraction,4,inputCount, ...
    spectrum.k(firstIndex),spectrum.k(lastIndex), ...
    spectrum.k(firstIndex)/base.kp,spectrum.k(lastIndex)/base.kp, ...
    selectedEnergyFraction,lowerOmittedEnergyFraction, ...
    upperOmittedEnergyFraction,targetEnergy, ...
    'VariableNames', {'Akp','targetEnergyFraction','energyCutoffKOverKp', ...
    'inputBinCount','inputLowerK','inputUpperK','inputLowerKOverKp', ...
    'inputUpperKOverKp','selectedEnergyFraction', ...
    'lowerOmittedEnergyFraction','upperOmittedEnergyFraction', ...
    'targetEnergy'});
writetable(selection,fullfile(finalCfg.output_dir, ...
    'phase1_energy9999_support_selection.csv'));
run_ow3d_eta22_inverse_smoke(finalCfg);

result = selection;
result.outputDir = string(finalCfg.output_dir);
end

function cfg = base_config(here,akp,akpCode,step)
cfg = struct();
cfg.alpha = 8.0;
cfg.akp = akp;
cfg.kd = 5.0;
cfg.step = step;
cfg.kp = 0.02790;
cfg.h = 179.2115;
cfg.Tp = 12.010552;
cfg.t_init = -480.422093;
cfg.dt = cfg.Tp/30;
cfg.design_focus_x = 11530.433252;
cfg.input_k_range = [0.007628,0.048220];
cfg.expected_support_count = 150;
cfg.output_dir = fullfile(here,'outputs',sprintf( ...
    'unused_alpha8_akp%03d_kd5',akpCode));
end
