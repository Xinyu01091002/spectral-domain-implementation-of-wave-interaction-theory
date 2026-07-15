% Alpha=8, Akp=0.10, kp*h=5 OW3D/MF12 eta22 smoke comparison.
% Metadata below are audited from the case-local OW_readme.txt. The output
% interval is every eight solver steps, and EP_01200 is the nominal t=0.

here = fileparts(mfilename('fullpath'));
caseConfig = struct();
caseConfig.alpha = 8.0;
caseConfig.akp = 0.10;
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
    'smoke_alpha8_akp010_kd5_step01200');

run_ow3d_phase_gate_smoke(caseConfig);
run_ow3d_eta22_inverse_smoke(caseConfig);
