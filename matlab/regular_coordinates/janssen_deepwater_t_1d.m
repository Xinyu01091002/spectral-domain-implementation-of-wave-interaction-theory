function result = janssen_deepwater_t_1d(kA, kB, kC, kD, g)
%JANSSEN_DEEPWATER_T_1D Janssen forced four-wave T kernel with audit fields.
%   RESULT stores the regular primitives used before any division by the
%   four-wave detuning. It deliberately does not form -T/detuning.

if nargin < 5
    g = 1;
end

[result.z2, result.z2Terms] = janssen_deepwater_z2_1d(kA, kB, kC, kD, g);
[result.w2, result.w2Terms] = janssen_deepwater_w2_1d(kA, kB, kC, kD, g);
result.b2 = janssen_deepwater_b2_1d(kA, kB, kC, kD, g);
omega = @(k) sqrt(g .* abs(k));
result.detuning = omega(kA) + omega(kB) - omega(kC) - omega(kD);
result.value = result.z2 + result.w2 + result.detuning .* result.b2.value;
end
