% Regression: MF12 target-mode forced oscillator and its t=0 family.
%
% The test uses only the linear target operator that remains after the
% lower-order MF12 products have been collected into QK and QD.

g = 9.81;
kappa = 0.73;
nu = sqrt(g .* kappa);
Omega = 1.41;
QK = 0.37;
QD = -0.22;
A = 0.81;
B = -0.19;
C = 0.13;
P = -0.08;
t = linspace(0, 4.2, 501);

D = Omega.^2 - g.*kappa;
G = (Omega.*QK - kappa.*QD) ./ D;
M = (-g.*QK + Omega.*QD) ./ D;

theta = Omega.*t;
U = A.*cos(theta) + B.*sin(theta);
V = A.*sin(theta) - B.*cos(theta);
etaParticular = G.*U;
phiParticular = M.*V;
etaHomogeneous = C.*cos(nu.*t) + (kappa./nu).*P.*sin(nu.*t);
phiHomogeneous = P.*cos(nu.*t) - (g./nu).*C.*sin(nu.*t);

etaDot = -Omega.*G.*V ...
    - C.*nu.*sin(nu.*t) + kappa.*P.*cos(nu.*t);
phiDot = Omega.*M.*U ...
    - P.*nu.*sin(nu.*t) - g.*C.*cos(nu.*t);
eta = etaParticular + etaHomogeneous;
phi = phiParticular + phiHomogeneous;
forcingKinematic = -QK.*V;
forcingDynamic = QD.*U;

kinematicResidual = max(abs(etaDot - kappa.*phi - forcingKinematic));
dynamicResidual = max(abs(phiDot + g.*eta - forcingDynamic));
assert(kinematicResidual < 2e-14 && dynamicResidual < 2e-14, ...
    'mf12_target_oscillator:boundaryResidual', ...
    'Particular plus homogeneous target does not solve the forced system.');

assert(abs((eta(1) - etaParticular(1)) - C) < 1e-14, ...
    'mf12_target_oscillator:t0EtaCoordinate', ...
    'C must directly shift the t=0 elevation target.');
assert(abs((phi(1) - phiParticular(1)) - P) < 1e-14, ...
    'mf12_target_oscillator:t0PhiCoordinate', ...
    'P must directly shift the t=0 mean-level potential target.');

% At resonance the forcing matrix is rank one.  Compatibility makes a
% phase-locked family possible, but the null-space coefficient remains free.
OmegaRes = nu;
QKRes = 0.29;
QDRes = g./OmegaRes .* QKRes;
matrixRes = [OmegaRes, kappa; g, OmegaRes];
assert(abs(det(matrixRes)) < 2e-14, ...
    'mf12_target_oscillator:resonantDeterminant', ...
    'The resonant target matrix must be singular.');
assert(abs(g.*QKRes - OmegaRes.*QDRes) < 2e-14, ...
    'mf12_target_oscillator:compatibility', ...
    'The constructed resonant forcing must satisfy compatibility.');
nullVector = [kappa; -OmegaRes];
assert(max(abs(matrixRes*nullVector)) < 2e-14, ...
    'mf12_target_oscillator:nullVector', ...
    'The resonant free-wave direction is not in the target null space.');

fprintf(['PASS: beta fixes the phase-locked particular only; ', ...
    '{C,P} remain explicit t=0 target coordinates.\n']);
