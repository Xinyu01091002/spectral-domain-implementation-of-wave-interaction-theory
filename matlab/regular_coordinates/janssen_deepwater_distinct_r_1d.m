function result = janssen_deepwater_distinct_r_1d(kA, kB, kC, g)
%JANSSEN_DEEPWATER_DISTINCT_R_1D Fixed-spectrum R for kA+kB-kC.
%   This is the regular Janssen coordinate reconstruction only. It excludes
%   the phase-locked free-wave image -T/detuning and any target coordinate.

if nargin < 4
    g = 1;
end

result.target = kA + kB - kC;
result.b2 = janssen_deepwater_b2_1d(result.target, kC, kA, kB, g);
result.b3 = janssen_deepwater_b3_1d(-result.target, kA, kB, kC, g);
omega = @(k) sqrt(g .* abs(k));
f = @(k) sqrt(omega(k) ./ (2 .* g));
h = @(k) sqrt(g ./ (2 .* omega(k)));
fProduct = f(kA) .* f(kB) .* f(kC);
result.eta = f(result.target) .* (result.b2.value + result.b3.value) ./ (2 .* fProduct);
result.phiS = h(result.target) .* (result.b2.value - result.b3.value) ./ (2 .* fProduct);
end
