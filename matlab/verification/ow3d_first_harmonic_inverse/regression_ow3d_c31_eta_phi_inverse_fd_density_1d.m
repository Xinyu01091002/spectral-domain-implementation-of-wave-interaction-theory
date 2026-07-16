% Synthetic two-observable coordinate round trip for the complete FD map.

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
[eta31Known,knownParts] = ...
    ow3d_apply_c31_kernel_plan_fd_density_1d(plan,cKnown);
yEta = cKnown+eta31Known;
yPhiS = knownParts.phiS1;
cfg = struct('tolerance',1e-12,'maxIterations',100,'damping',1);
etaInverse = ow3d_inverse_c31_eta_fd_density_1d(yEta,plan,cfg);
phiInverse = ow3d_inverse_c31_phi_fd_density_1d(yPhiS,plan,cfg);

etaRecovery = norm(etaInverse.c-cKnown)./norm(cKnown);
phiRecovery = norm(phiInverse.c-cKnown)./norm(cKnown);
coordinateMismatch = norm(etaInverse.c-phiInverse.c)./norm(cKnown);
etaFromPhiError = norm(phiInverse.eta1-yEta)./norm(yEta);
phiFromEtaError = norm(etaInverse.phiS1-yPhiS)./norm(yPhiS);
maximumError = max([etaRecovery,phiRecovery,coordinateMismatch, ...
    etaFromPhiError,phiFromEtaError]);
assert(maximumError < 2e-11, ...
    'ow3d_c31_eta_phi_inverse:roundTrip', ...
    'The complete eta/phi coordinate inverses did not recover one c.');
assert(phiInverse.etaPolicy == ...
    "independent_forward_only_not_used_by_inverse", ...
    'ow3d_c31_eta_phi_inverse:etaPolicy', ...
    'The phi inverse no longer documents the independent eta gate.');
fprintf(['PASS complete eta/phi coordinate inverse: eta %.3e, ', ...
    'phi %.3e, c mismatch %.3e, eta<-phi %.3e, phi<-eta %.3e\n'], ...
    etaRecovery,phiRecovery,coordinateMismatch,etaFromPhiError, ...
    phiFromEtaError);
