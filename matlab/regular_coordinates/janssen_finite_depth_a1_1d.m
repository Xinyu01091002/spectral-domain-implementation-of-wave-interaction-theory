function value = janssen_finite_depth_a1_1d(kA, kB, kC, g, h)
%JANSSEN_FINITE_DEPTH_A1_1D Janssen arbitrary-depth A^(1) in signed 1-D.

janssen_finite_depth_assert_scalar_wavenumbers_1d(kA, kB, kC);
omega = @(k) janssen_finite_depth_omega_1d(k, g, h);
value = -janssen_finite_depth_vminus_1d(kA, kB, kC, g, h) ./ ...
    (omega(kA) - omega(kB) - omega(kC));
end
