function result = run_ow3d_fd_c31_eta_phi_coordinate_case(akp,step)
%RUN_OW3D_FD_C31_ETA_PHI_COORDINATE_CASE Public complete-pair entry point.
if nargin < 1
    akp = 0.10;
end
if nargin < 2
    step = 1200;
end
result = run_ow3d_fd_c31_phi_eta_only_case(akp,step);
end
