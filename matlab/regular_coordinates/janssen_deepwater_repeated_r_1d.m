function result = janssen_deepwater_repeated_r_1d(kPrimary, kSecondary, g)
%JANSSEN_DEEPWATER_REPEATED_R_1D Fixed-spectrum R for 2kPrimary-kSecondary.
%   This is the regular Janssen coordinate reconstruction only. It excludes
%   the phase-locked free-wave image -T/detuning and any target coordinate.

if nargin < 3
    g = 1;
end

result.target = 2 .* kPrimary - kSecondary;
result.b2 = janssen_deepwater_b2_1d(result.target, kSecondary, kPrimary, kPrimary, g);
result.b3 = janssen_deepwater_b3_1d(-result.target, kPrimary, kPrimary, kSecondary, g);
omega = @(k) sqrt(g .* abs(k));
f = @(k) sqrt(omega(k) ./ (2 .* g));
h = @(k) sqrt(g ./ (2 .* omega(k)));
fProduct = f(kPrimary).^2 .* f(kSecondary);
result.eta = f(result.target) .* (result.b2.value + result.b3.value) ./ (4 .* fProduct);
result.phiS = h(result.target) .* (result.b2.value - result.b3.value) ./ (4 .* fProduct);
end
