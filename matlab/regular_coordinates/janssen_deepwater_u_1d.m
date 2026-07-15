function value = janssen_deepwater_u_1d(kA, kB, kC, kD, g)
%JANSSEN_DEEPWATER_U_1D Signed deep-water quartic U kernel.

if nargin < 5
    g = 1;
end

omega = @(k) sqrt(g .* abs(k));
q = @(k) abs(k);

value = 1 ./ 16 .* sqrt(omega(kC) .* omega(kD) ./ (omega(kA) .* omega(kB))) .* ( ...
    2 .* (abs(kA).^2 .* q(kB) + abs(kB).^2 .* q(kA)) ...
    - q(kA) .* q(kB) .* (q(kA + kC) + q(kB + kC) + q(kA + kD) + q(kB + kD)) ...
    );
end
