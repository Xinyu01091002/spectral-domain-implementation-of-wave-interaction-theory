function result = janssen_deepwater_b2_1d(kA, kB, kC, kD, g)
%JANSSEN_DEEPWATER_B2_1D Six-term Janssen Appendix-A deep-water B2 kernel.
%   RESULT.TERMS preserves the six atomic terms in their source order.  The
%   explicit decomposition is intentional: it is the regression boundary
%   between the Mathematica reference and a future MATLAB R reconstruction.
%   This function neither modifies MF12 nor supplies a target free wave.

if nargin < 5
    g = 1;
end

a1 = @(p, q, r) janssen_deepwater_a1_1d(p, q, r, g);
a3 = @(p, q, r) janssen_deepwater_a3_1d(p, q, r, g);

result.terms = [ ...
    a1(kB, kD, kB - kD) .* a1(kC, kA, kC - kA), ...
    -a1(kD, kB, kD - kB) .* a1(kA, kC, kA - kC), ...
    a1(kB, kC, kB - kC) .* a1(kD, kA, kD - kA), ...
    -a1(kC, kB, kC - kB) .* a1(kA, kD, kA - kD), ...
    -a1(kA + kB, kA, kB) .* a1(kC + kD, kC, kD), ...
    a3(-kA - kB, kA, kB) .* a3(-kC - kD, kC, kD) ...
    ];
result.value = sum(result.terms, 2);
end
