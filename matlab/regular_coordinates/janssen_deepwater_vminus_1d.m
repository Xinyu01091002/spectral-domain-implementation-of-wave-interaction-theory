function value = janssen_deepwater_vminus_1d(kA, kB, kC, g)
%JANSSEN_DEEPWATER_VMINUS_1D Signed deep-water V^- interaction kernel.

if nargin < 4
    g = 1;
end

omega = @(k) sqrt(g .* abs(k));
q = @(k) abs(k);
dotProduct = @(kL, kR) kL .* kR;

value = 1 ./ (4 * sqrt(2)) .* ( ...
    (dotProduct(kA, kB) - q(kA) .* q(kB)) .* sqrt(g .* omega(kC) ./ (omega(kA) .* omega(kB))) ...
    + (dotProduct(kA, kC) - q(kA) .* q(kC)) .* sqrt(g .* omega(kB) ./ (omega(kA) .* omega(kC))) ...
    + (dotProduct(kB, kC) + q(kB) .* q(kC)) .* sqrt(g .* omega(kA) ./ (omega(kB) .* omega(kC))) ...
    );
end
