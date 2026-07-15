function result = run_ow3d_alpha8_finite_depth_energy_case( ...
    akp,kd,step,energyFraction,includeDeepwaterComparators)
%RUN_OW3D_ALPHA8_FINITE_DEPTH_ENERGY_CASE Native-grid energy-support case.
%   Supports the available Alpha=8 OW3D depth families kp*h=1 and kp*h=5.
%   The input support is selected from the complete separated phase-1 eta
%   sector only; phase-2 and phase-3 data never enter the inverse.

if nargin<3, step = 1200; end
if nargin<4, energyFraction = 0.9999; end
if nargin<5, includeDeepwaterComparators = false; end

assert(isscalar(akp) && ismember(round(100*akp),10:22), ...
    'finite_depth_energy:akp', ...
    'akp must be one available 0.10--0.22 case.');
assert(isscalar(kd) && ismember(kd,[1,5]), ...
    'finite_depth_energy:kd','Only the available kp*h=1 or 5 is allowed.');
assert(isscalar(step) && step==round(step), ...
    'finite_depth_energy:step','step must be an integer snapshot index.');
assert(isscalar(energyFraction) && energyFraction>0 && energyFraction<1, ...
    'finite_depth_energy:fraction', ...
    'energyFraction must lie strictly between zero and one.');

here = fileparts(mfilename('fullpath'));
akpCode = round(100*akp);
kdCode = round(kd);
energyCode = regexprep(sprintf('%.6f',energyFraction),'^0\.|0+$','');
base = base_config(here,akp,akpCode,kd,kdCode,step);

probe = base;
probe.output_dir = fullfile(here,'outputs',sprintf( ...
    'support_probe_energy%s_alpha8_akp%03d_kd%d_step%05d', ...
    energyCode,akpCode,kdCode,step));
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
assert(~isempty(relativeLast), ...
    'finite_depth_energy:fixedLowerInsufficient', ...
    ['The initialized lower edge cannot reach the requested energy ', ...
    'fraction. Inspect the low-k sector before changing its semantics.']);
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
    'energy%s_alpha8_akp%03d_kd%d_step%05d', ...
    energyCode,akpCode,kdCode,step));
finalCfg.input_k_range = [spectrum.k(firstIndex),spectrum.k(lastIndex)];
finalCfg.expected_support_count = inputCount;
finalCfg.include_deepwater_comparators = logical(includeDeepwaterComparators);
sharedPlanDir = fullfile(here,'outputs','shared_c31_plans');
if ~isfolder(sharedPlanDir), mkdir(sharedPlanDir); end
finalCfg.plan_path = fullfile(sharedPlanDir,sprintf( ...
    'c31_kernel_plan_n%d_kd%d.mat',inputCount,kdCode));

run_ow3d_phase_gate_smoke(finalCfg);
selection = table(akp,kd,energyFraction,4,inputCount, ...
    spectrum.k(firstIndex),spectrum.k(lastIndex), ...
    spectrum.k(firstIndex)/base.kp,spectrum.k(lastIndex)/base.kp, ...
    selectedEnergyFraction,lowerOmittedEnergyFraction, ...
    upperOmittedEnergyFraction,targetEnergy, ...
    'VariableNames', {'Akp','kd','targetEnergyFraction', ...
    'energyCutoffKOverKp','inputBinCount','inputLowerK','inputUpperK', ...
    'inputLowerKOverKp','inputUpperKOverKp','selectedEnergyFraction', ...
    'lowerOmittedEnergyFraction','upperOmittedEnergyFraction', ...
    'targetEnergy'});
writetable(selection,fullfile(finalCfg.output_dir, ...
    'phase1_energy9999_support_selection.csv'));
run_ow3d_eta22_inverse_smoke(finalCfg);

result = selection;
result.outputDir = string(finalCfg.output_dir);
end

function cfg = base_config(here,akp,akpCode,kd,kdCode,step)
cfg = struct();
cfg.alpha = 8.0;
cfg.akp = akp;
cfg.kd = kd;
cfg.step = step;
cfg.kp = 0.02790;
switch kdCode
    case 1
        cfg.h = 35.8423;
        cfg.Tp = 13.761997;
        cfg.t_init = -550.479884;
    case 5
        cfg.h = 179.2115;
        cfg.Tp = 12.010552;
        cfg.t_init = -480.422093;
end
cfg.dt = cfg.Tp/30;
cfg.design_focus_x = 11530.433252;
cfg.input_k_range = [0.007628,0.048220];
cfg.expected_support_count = 150;
% The kp*h=1, Akp=0.18 map is still contractive but does not reach 1e-11
% within the smoke driver's default 50 iterations.  Keep undamped Picard
% and extend only the iteration ceiling; the convergence trace is exported.
cfg.inverse_max_iterations = 200;
cfg.output_dir = fullfile(here,'outputs',sprintf( ...
    'unused_alpha8_akp%03d_kd%d',akpCode,kdCode));
end
