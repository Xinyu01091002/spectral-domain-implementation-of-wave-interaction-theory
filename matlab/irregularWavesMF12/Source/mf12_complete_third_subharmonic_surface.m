function [eta, phiS] = mf12_complete_third_subharmonic_surface(coeffs, x)
%MF12_COMPLETE_THIRD_SUBHARMONIC_SURFACE Reconstruct all order-3 difference branches at t=0.
%   Includes n-2m, 2n-m, and every n +/- m +/- p branch with at least one
%   negative sign. This is a diagnostic reconstruction; it does not choose a
%   finite target-free-mode convention.

eta = zeros(size(x));
phiS = zeros(size(x));

pairIndex = 0;
for n = 1:coeffs.N
    for m = (n + 1):coeffs.N
        pairIndex = pairIndex + 1;
        idx = 2 * pairIndex; % pm=-1 in the direct-coefficient ordering
        [eta, phiS] = add_term(eta, phiS, x, coeffs.kx_np2m(idx), ...
            coeffs.G_np2m(idx), coeffs.mu_np2m(idx), ...
            coeffs.A_np2m(idx), coeffs.B_np2m(idx), 1);
        [eta, phiS] = add_term(eta, phiS, x, coeffs.kx_2npm(idx), ...
            coeffs.G_2npm(idx), coeffs.mu_2npm(idx), ...
            coeffs.A_2npm(idx), coeffs.B_2npm(idx), 1);
    end
end

tripleIndex = 0;
for n = 1:coeffs.N
    for m = (n + 1):coeffs.N
        for signM = [1, -1]
            for p = (m + 1):coeffs.N
                for signP = [1, -1]
                    tripleIndex = tripleIndex + 1;
                    if signM == 1 && signP == 1
                        continue;
                    end
                    [eta, phiS] = add_term(eta, phiS, x, coeffs.kx_npmpp(tripleIndex), ...
                        coeffs.G_npmpp(tripleIndex), coeffs.mu_npmpp(tripleIndex), ...
                        coeffs.A_npmpp(tripleIndex), coeffs.B_npmpp(tripleIndex), 2);
                end
            end
        end
    end
end
end

function [eta, phiS] = add_term(eta, phiS, x, kx, G, mu, A, B, factor)
theta = -kx * x;
eta = eta + factor * G * (A * cos(theta) + B * sin(theta));
phiS = phiS + factor * mu * (A * sin(theta) - B * cos(theta));
end
