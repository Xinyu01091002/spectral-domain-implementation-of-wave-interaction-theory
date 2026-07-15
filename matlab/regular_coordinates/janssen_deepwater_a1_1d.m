function value = janssen_deepwater_a1_1d(kA, kB, kC, g)
%JANSSEN_DEEPWATER_A1_1D Janssen Appendix-A deep-water A1 kernel in 1-D.
%   Signed scalar wavenumbers are retained exactly.  This helper is not
%   connected to MF12 reconstruction; it is a verified primitive for a
%   future regular-coordinate layer.

if nargin < 4
    g = 1;
end

omega = @(k) sqrt(g .* abs(k));
value = -janssen_deepwater_vminus_1d(kA, kB, kC, g) ./ ...
    (omega(kA) - omega(kB) - omega(kC));
end
