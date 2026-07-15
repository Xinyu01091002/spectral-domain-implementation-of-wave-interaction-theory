function value = janssen_finite_depth_a3_1d(kA, kB, kC, g, h)
%JANSSEN_FINITE_DEPTH_A3_1D Janssen arbitrary-depth A^(3) in signed 1-D.

janssen_finite_depth_assert_scalar_wavenumbers_1d(kA, kB, kC);
omega = @(k) janssen_finite_depth_omega_1d(k, g, h);
value = -janssen_finite_depth_vplus_1d(kA, kB, kC, g, h) ./ ...
    (omega(kA) + omega(kB) + omega(kC));
end
