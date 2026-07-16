% Synthetic eta-only inverse round trip for the finite-depth pair plan.

scriptDirectory = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(fileparts(scriptDirectory));
run(fullfile(matlabDirectory,'setup_paths.m'));

g = 9.81;
h = 1.0;
kp = 1.0;
N = 17;
support = [0.575,1.425];
dk = diff(support)./N;
k = support(1)+((1:N).'-0.5).*dk;
cKnown = 0.01.*exp(-0.5.*((k-kp)./0.18).^2).* ...
    exp(1i.*(0.4.*(k-kp)-0.2.*(k-kp).^2));
plan = ow3d_build_c31_kernel_plan_fd_density_1d(k,support,g,h,kp);
[c31Known,knownParts] = ...
    ow3d_apply_c31_kernel_plan_fd_density_1d(plan,cKnown);
yEta = cKnown+c31Known;
inverse = ow3d_inverse_c31_eta_fd_density_1d(yEta,plan, ...
    struct('tolerance',1e-12,'maxIterations',100,'damping',1));

recoveryError = norm(inverse.c-cKnown)./norm(cKnown);
phiForwardError = norm(inverse.phiS1-knownParts.phiS1)./ ...
    norm(knownParts.phiS1);
oneStepError = norm(inverse.oneStepC-cKnown)./norm(cKnown);
assert(max([recoveryError,phiForwardError]) < 2e-11, ...
    'ow3d_c31_eta_inverse:roundTrip', ...
    'The eta-only inverse did not recover the known primary and phiS map.');
expectedPhiPolicy = "independent_forward_only_not_used_by_inverse";
assert(inverse.phiPolicy == expectedPhiPolicy, ...
    'ow3d_c31_eta_inverse:phiPolicy', ...
    'The synthetic inverse no longer documents the independent phiS gate.');
fprintf(['PASS eta-only C31 inverse: recovery %.3e, phi forward %.3e, ', ...
    'one-step %.3e, iterations %d\n'],recoveryError,phiForwardError, ...
    oneStepError,inverse.iterations);
