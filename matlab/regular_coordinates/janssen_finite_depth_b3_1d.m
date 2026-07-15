function result = janssen_finite_depth_b3_1d(kA, kB, kC, kD, g, h)
%JANSSEN_FINITE_DEPTH_B3_1D Janssen arbitrary-depth B^(3).

janssen_finite_depth_assert_scalar_wavenumbers_1d(kA, kB, kC, kD);
result.momentumResidual = kA + kB + kC - kD;
momentumScale = max(1, sum(abs([kA, kB, kC, kD])));
result.onMomentumShell = abs(result.momentumResidual) <= ...
    64 .* eps(momentumScale);
assert(result.onMomentumShell, ...
    'janssen_finite_depth_b3:momentumShell', ...
    'B^(3) requires kA+kB+kC-kD=0.');
[result.z3, result.z3Terms] = ...
    janssen_finite_depth_z3_1d(kA, kB, kC, kD, g, h);
[result.w1, result.w1Terms] = ...
    janssen_finite_depth_w1_1d(kD, kC, kB, kA, g, h);
omega = @(k) janssen_finite_depth_omega_1d(k, g, h);
result.denominator = omega(kA) + omega(kB) + omega(kC) - omega(kD);
result.value = -(result.z3 + 3 .* result.w1) ./ result.denominator;
end
