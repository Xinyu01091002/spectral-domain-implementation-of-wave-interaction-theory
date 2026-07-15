% Second primary-support sensitivity point: 225 contiguous native bins.
% The lower edge is unchanged and the upper edge is 2.4609 kp. This remains
% a diagnostic support choice based only on OW3D phase-1/phi consistency;
% eta22 data are not used to define the support or the inverse.

here = fileparts(mfilename('fullpath'));
dk = 2*pi/23061;
firstMode = 28;
inputCount = 225;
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
    'smoke_alpha8_akp015_kd5_input225_step01200');
caseConfig.include_deepwater_comparators = false;

run_ow3d_phase_gate_smoke(caseConfig);
run_ow3d_eta22_inverse_smoke(caseConfig);
