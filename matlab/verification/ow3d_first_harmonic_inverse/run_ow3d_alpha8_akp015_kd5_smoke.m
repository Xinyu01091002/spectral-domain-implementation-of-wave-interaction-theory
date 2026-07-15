% Alpha=8, Akp=0.15, kp*h=5 OW3D/MF12 eta22 comparison.
% Metadata below are audited from the case-local OW_readme.txt. EP_01200 is
% the nominal t=0 snapshot. The two extra coordinate routes are explicitly
% deep-water diagnostics evaluated at this finite but deep-water-like case.

here = fileparts(mfilename('fullpath'));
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
caseConfig.input_k_range = [0.007628, 0.048220];
caseConfig.expected_support_count = 150;
caseConfig.output_dir = fullfile(here, 'outputs', ...
    'smoke_alpha8_akp015_kd5_step01200');
caseConfig.plan_path = fullfile(here, 'outputs', ...
    'smoke_alpha8_akp010_kd5_step01200', ...
    'c31_kernel_plan_n150_kd5.mat');
caseConfig.include_deepwater_comparators = true;

run_ow3d_phase_gate_smoke(caseConfig);
run_ow3d_eta22_inverse_smoke(caseConfig);
