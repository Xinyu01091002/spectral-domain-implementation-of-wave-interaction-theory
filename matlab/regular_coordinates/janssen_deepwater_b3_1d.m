function result = janssen_deepwater_b3_1d(kA, kB, kC, kD, g)
%JANSSEN_DEEPWATER_B3_1D Janssen deep-water B3 kernel with audit fields.
%   RESULT retains the Z3/W1 raw terms used to form B3. It is a verified
%   primitive only and does not alter MF12 or prescribe target coordinates.

if nargin < 5
    g = 1;
end

[result.z3, result.z3Terms] = janssen_deepwater_z3_1d(kA, kB, kC, kD, g);
[result.w1, result.w1Terms] = janssen_deepwater_w1_1d(kD, kC, kB, kA, g);
omega = @(k) sqrt(g .* abs(k));
result.denominator = omega(kA) + omega(kB) + omega(kC) - omega(kD);
result.value = -(result.z3 + 3 .* result.w1) ./ result.denominator;
end
