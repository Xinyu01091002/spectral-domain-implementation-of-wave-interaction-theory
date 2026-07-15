% Regression of the cached continuous-density C31 plan against public APIs.

scriptDirectory = fileparts(mfilename('fullpath'));
matlabDirectory = fileparts(fileparts(scriptDirectory));
run(fullfile(matlabDirectory, 'setup_paths.m'));

g = 9.81;
h = 1.0;
kp = 1.0;
N = 7;
support = [0.65, 1.35];
dk = diff(support)/N;
k = support(1) + ((1:N).'-0.5).*dk;
c = 0.018 .* exp(-((k-kp)./0.24).^2) .* ...
    exp(1i.*linspace(-0.3,0.25,N).');

plan = ow3d_build_c31_kernel_plan_fd_density_1d(k, support, g, h, kp);
[actual, actualParts] = ...
    ow3d_apply_c31_kernel_plan_fd_density_1d(plan, c);
[~, ~, diagonalMap] = janssen_fd_action_density_primary_map_1d( ...
    real(c), imag(c), k, support, g, h, kp);
coeffs = struct('a',real(c),'b',imag(c),'kx',k,'ky',zeros(size(k)), ...
    'g',g,'h',h);
catalogue = janssen_finite_depth_ordered_offdiagonal_coefficients_1d( ...
    coeffs, kp);
expectedOffdiagonal = complex(zeros(N,1));
for targetIndex = 1:N
    [distance, catalogueIndex] = min(abs(catalogue.kx-k(targetIndex)));
    if distance <= 128*eps(max(1,max(k)))
        expectedOffdiagonal(targetIndex) = ...
            catalogue.etaCoefficient(catalogueIndex);
    end
end
expected = diagonalMap.dEtaDiagonal(:) + expectedOffdiagonal;
relativeDiagonal = norm(actualParts.diagonal-diagonalMap.dEtaDiagonal(:)) ./ ...
    max(norm(diagonalMap.dEtaDiagonal), eps);
relativeOffdiagonal = norm(actualParts.offdiagonal-expectedOffdiagonal) ./ ...
    max(norm(expectedOffdiagonal), eps);
relativeTotal = norm(actual-expected) ./ max(norm(expected), eps);
fprintf(['C31 cached-plan pre-assert errors ', ...
    '{diagonal,offdiagonal,total}={%.3e,%.3e,%.3e}\n'], ...
    relativeDiagonal, relativeOffdiagonal, relativeTotal);
withinTolerance = [relativeDiagonal < 2*10^(-12), ...
    relativeOffdiagonal < 2*10^(-11), ...
    relativeTotal < 2*10^(-11)];
assert(all(withinTolerance), 'ow3d_c31_plan_regression:mismatch', ...
    'Cached C31 plan does not match the public coefficient APIs.');
fprintf(['PASS C31 cached plan: relative errors ', ...
    '{diagonal,offdiagonal,total}={%.3e,%.3e,%.3e}\n'], ...
    relativeDiagonal, relativeOffdiagonal, relativeTotal);
