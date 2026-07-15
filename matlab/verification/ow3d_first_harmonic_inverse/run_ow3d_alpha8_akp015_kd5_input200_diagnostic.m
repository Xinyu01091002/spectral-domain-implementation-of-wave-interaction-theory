% Diagnostic expansion of the inferred primary support from 150 to 200
% contiguous native bins. The lower edge is unchanged; the upper edge grows
% from 1.7285 kp to 2.2168 kp, where the independent eta/phi phase-1 pair
% remains close to the finite-depth linear relation. This is a sensitivity
% test, not a redefinition of the accepted primary support.

here = fileparts(mfilename('fullpath'));
dk = 2*pi/23061;
firstMode = 28;
inputCount = 200;
lastMode = firstMode+inputCount-1;

caseConfig = struct();
caseConfig.alpha = 8.0;
caseConfig.akp = 0.15;
caseConfig.kd = 5.0;
caseConfig.step = 1200;
caseConfig.kp = 0.02790;
caseConfig.h = 179.2115;
caseConfig.Tp = 12.010552;
caseConfig.t_init = -480.422093;
caseConfig.dt = caseConfig.Tp/30;
caseConfig.design_focus_x = 11530.433252;
caseConfig.input_k_range = [firstMode,lastMode].*dk;
caseConfig.expected_support_count = inputCount;
caseConfig.output_dir = fullfile(here,'outputs', ...
    'smoke_alpha8_akp015_kd5_input200_step01200');
caseConfig.include_deepwater_comparators = false;

run_ow3d_phase_gate_smoke(caseConfig);
run_ow3d_eta22_inverse_smoke(caseConfig);
