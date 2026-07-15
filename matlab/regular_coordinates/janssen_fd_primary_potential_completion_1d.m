function result = janssen_fd_primary_potential_completion_1d( ...
    kinematicResidual, kPrimary, omegaPrimary, g, Lx)
%JANSSEN_FD_PRIMARY_POTENTIAL_COMPLETION_1D Kinematic coordinate closure.
%   Project the cubic kinematic residual onto every primary harmonic and
%   solve the only nonsingular scalar equation left after the Hamiltonian
%   frequency has been fixed:
%
%     q_i delta(psi_i) = [r_eta]_{k_i},
%     q_i = omega_i^2/g.
%
%   This is an algebraic coordinate completion, not a fit: only the
%   kinematic equation is used.  The dynamic Bernoulli equation remains
%   an independent validation gate.

kinematicResidual = reshape(kinematicResidual, 1, []);
kPrimary = kPrimary(:);
omegaPrimary = omegaPrimary(:);
assert(numel(kPrimary) == numel(omegaPrimary) && ...
    all(isfinite([kinematicResidual(:); kPrimary; omegaPrimary])) && ...
    all(kPrimary > 0) && all(omegaPrimary > 0) && ...
    isscalar(g) && isfinite(g) && g > 0 && ...
    isscalar(Lx) && isfinite(Lx) && Lx > 0, ...
    'janssen_fd_primary_potential_completion:input', ...
    'Finite positive primary data and a finite residual are required.');

N = numel(kinematicResidual);
dk = 2 .* pi ./ Lx;
spectrum = fft(kinematicResidual) ./ N;
residualCoefficient = complex(zeros(numel(kPrimary), 1));
for index = 1:numel(kPrimary)
    bin = mod(round(kPrimary(index) ./ dk), N) + 1;
    residualCoefficient(index) = 2 .* spectrum(bin);
end
q = omegaPrimary .^ 2 ./ g;
result.kx = kPrimary;
result.q = q;
result.kinematicResidualCoefficient = residualCoefficient;
result.deltaPsiCoefficient = residualCoefficient ./ q;
result.deltaPhiSCoefficient = result.deltaPsiCoefficient;
result.rule = "delta_psi_primary_equals_r_eta_primary_over_q";
result.informationAdded = false;
result.dynamicEquationUsed = false;
result.gauge = "periodic_zero_mean_level_zero_uniform_current";
end
