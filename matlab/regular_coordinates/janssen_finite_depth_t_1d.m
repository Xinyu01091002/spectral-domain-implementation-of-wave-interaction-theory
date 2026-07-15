function result = ...
    janssen_finite_depth_t_1d(kA, kB, kC, kD, g, h)
%JANSSEN_FINITE_DEPTH_T_1D Finite-depth Zakharov four-wave kernel.
%   Evaluate the regular off-collision Janssen combination
%
%     T = Z^(2) + W^(2) + DeltaOmega B^(2),
%
%   on kA+kB-kC-kD=0.  No division by DeltaOmega is formed.  Exact
%   action-diagonal collisions contain removable internal singularities
%   and deliberately belong to a separate diagonal-limit primitive.

janssen_finite_depth_assert_scalar_wavenumbers_1d(kA, kB, kC, kD);
momentumResidual = kA + kB - kC - kD;
momentumScale = max(1, sum(abs([kA, kB, kC, kD])));
assert(abs(momentumResidual) <= 64 .* eps(momentumScale), ...
    'janssen_finite_depth_t:momentumShell', ...
    'T requires kA+kB-kC-kD=0.');

[result.z2, result.z2Terms] = ...
    janssen_finite_depth_z2_1d(kA, kB, kC, kD, g, h);
[result.w2, result.w2Terms] = ...
    janssen_finite_depth_w2_1d(kA, kB, kC, kD, g, h);
result.b2 = janssen_finite_depth_b2_1d(kA, kB, kC, kD, g, h);
omega = @(k) janssen_finite_depth_omega_1d(k, g, h);
result.detuning = omega(kA) + omega(kB) - omega(kC) - omega(kD);
result.value = result.z2 + result.w2 ...
    + result.detuning .* result.b2.value;
result.momentumResidual = momentumResidual;
result.scope = "off_collision_momentum_shell";
result.depth = h;
end
