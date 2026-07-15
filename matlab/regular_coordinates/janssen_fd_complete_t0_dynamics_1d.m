function result = janssen_fd_complete_t0_dynamics_1d(coeffs, kp)
%JANSSEN_FD_COMPLETE_T0_DYNAMICS_1D Complete cubic canonical velocity.
%   Assemble every coefficient velocity that is determined at t=0 without
%   adding an instantaneous target coordinate:
%
%     primary:  dot(c_i) = -i nu_i c_i,
%     target:   c_K(0)=0, dot(c_K)(0) from off-collision Zakharov T.
%
%   The selected primary frequency is the periodic zero-mean-level,
%   zero-current regular 2H+R gauge.  The strict-1-D induced-mean-motion
%   frequency is retained in the nested frequency audit structure.

frequency = janssen_fd_primary_nonlinear_frequency_1d(coeffs, kp);
target = janssen_fd_target_free_velocity_coefficients_1d(coeffs, kp);
c = coeffs.a(:).' + 1i .* coeffs.b(:).';
k = coeffs.kx(:).';
omega = janssen_finite_depth_omega_1d(k, coeffs.g, coeffs.h);
mu = -coeffs.g ./ omega;
dotPrimary = -1i .* frequency.frequencyShift .* c;
dotPrimaryPsi = 1i .* mu .* dotPrimary;

result.primary.kx = k(:);
result.primary.c = c(:);
result.primary.frequencyShift = frequency.frequencyShift(:);
result.primary.dotC = dotPrimary(:);
result.primary.dotEtaCoefficient = dotPrimary(:);
result.primary.dotPhiSCoefficient = dotPrimaryPsi(:);
result.target = target;
result.frequency = frequency;
result.instantaneousTargetCoordinate = "b_K(0)=0";
result.completeVelocitySectors = ...
    "primary_regular_frequency_plus_nonprimary_Zakharov_forcing";
result.detuningDivisionUsed = false;
result.gauge = "periodic_zero_mean_level_zero_uniform_current";
result.order = "cubic_t0_coefficient_velocity";
end
