function value = janssen_finite_depth_q_1d(k, g, h)
%JANSSEN_FINITE_DEPTH_Q_1D Janssen q_h=omega_h^2/g.

omega = janssen_finite_depth_omega_1d(k, g, h);
value = omega.^2 ./ g;
end
