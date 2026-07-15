function result = ...
    janssen_fd_primary_nonlinear_frequency_1d(coeffs, kp)
%JANSSEN_FD_PRIMARY_NONLINEAR_FREQUENCY_1D Cubic regular frequency shift.
%   Return nu_i in dot(c_i)=-i(omega_i+nu_i)c_i for discrete canonical
%   elevation atoms in the periodic, zero-mean-level, zero-uniform-current
%   gauge.  Self and cross terms use the regular 2H+R trivial kernel:
%
%     nu_i = nu_self_i |c_i|^2
%            + sum_{j~=i} 2 T_regular(i,j)|c_j|^2/(4 f_j^2).
%
%   The strict-1-D modulated Janssen frequency, including induced mean
%   motion, is also returned for audit but is not selected by default.

required = {'a', 'b', 'kx', 'ky', 'g', 'h'};
for fieldIndex = 1:numel(required)
    assert(isfield(coeffs, required{fieldIndex}), ...
        'janssen_fd_primary_frequency:missingField', ...
        'coeffs is missing field %s.', required{fieldIndex});
end
c = coeffs.a(:).' + 1i .* coeffs.b(:).';
k = coeffs.kx(:).';
ky = coeffs.ky(:).';
g = coeffs.g;
h = coeffs.h;
N = numel(c);
assert(N >= 1 && numel(k) == N && numel(ky) == N && ...
    all(isfinite(c)) && all(isfinite(k) & k > 0) && ...
    numel(unique(k)) == N && all(abs(ky) < 1e-12), ...
    'janssen_fd_primary_frequency:scope', ...
    'Distinct positive finite unidirectional atoms are required.');
assert(isscalar(kp) && isfinite(kp) && kp > 0 && ...
    isscalar(h) && h > 0 && kp * h >= 0.6, ...
    'janssen_fd_primary_frequency:depthGate', ...
    'The primary-frequency gate requires k_p h>=0.6.');

omega = janssen_finite_depth_omega_1d(k, g, h);
fSquared = omega ./ (2 .* g);
selfContribution = zeros(1, N);
modulatedSelfContribution = zeros(1, N);
crossContribution = zeros(N, N);
modulatedCrossContribution = zeros(N, N);
crossKernel = nan(N, N);
modulatedCrossKernel = nan(N, N);
relativePathSpread = nan(N, N);
for targetIndex = 1:N
    self = janssen_finite_depth_single_wave_action_1d( ...
        k(targetIndex), g, h);
    tau = tanh(k(targetIndex) .* h);
    regularZakharovSelf = k(targetIndex) .^ 3 .* ...
        (9 .* tau .^ 4 - 10 .* tau .^ 2 + 9) ./ ...
        (8 .* tau .^ 3);
    regularSelfFrequency = g .* regularZakharovSelf ./ ...
        (2 .* omega(targetIndex));
    selfContribution(targetIndex) = regularSelfFrequency .* ...
        abs(c(targetIndex)) .^ 2;
    modulatedSelfContribution(targetIndex) = ...
        self.nonlinearFrequency .* abs(c(targetIndex)) .^ 2;
    for actionIndex = 1:N
        if actionIndex == targetIndex
            continue;
        end
        regular = janssen_fd_zakharov_trivial_regular_1d( ...
            k(targetIndex), k(actionIndex), g, h);
        diagonal = janssen_fd_zakharov_diagonal_cross_1d( ...
            k(targetIndex), k(actionIndex), g, h);
        tOne = mean([diagonal.placementOne.pathOneLimit, ...
            diagonal.placementOne.pathTwoLimit]);
        tTwo = mean([diagonal.placementTwo.pathOneLimit, ...
            diagonal.placementTwo.pathTwoLimit]);
        modulatedKernelSum = tOne + tTwo;
        kernelSum = 2 .* regular.value;
        crossKernel(targetIndex, actionIndex) = regular.value;
        modulatedCrossKernel(targetIndex, actionIndex) = ...
            0.5 .* modulatedKernelSum;
        relativePathSpread(targetIndex, actionIndex) = ...
            diagonal.relativePathSpread;
        crossContribution(targetIndex, actionIndex) = ...
            kernelSum ./ (4 .* fSquared(actionIndex)) .* ...
            abs(c(actionIndex)) .^ 2;
        modulatedCrossContribution(targetIndex, actionIndex) = ...
            modulatedKernelSum ./ (4 .* fSquared(actionIndex)) .* ...
            abs(c(actionIndex)) .^ 2;
    end
end

result.omega = omega;
result.frequencyShift = selfContribution + sum(crossContribution, 2).';
result.modulatedFrequencyShift = modulatedSelfContribution + ...
    sum(modulatedCrossContribution, 2).';
result.selfContribution = selfContribution;
result.modulatedSelfContribution = modulatedSelfContribution;
result.crossContribution = crossContribution;
result.modulatedCrossContribution = modulatedCrossContribution;
result.crossKernel = crossKernel;
result.modulatedCrossKernel = modulatedCrossKernel;
result.relativePathSpread = relativePathSpread;
result.c = c;
result.kx = k;
result.depth = h;
result.kp = kp;
result.order = "omega_plus_cubic_regular_action_frequency";
result.diagonalGauge = ...
    "periodic_zero_mean_level_zero_uniform_current_regular_2H_plus_R";
result.modulatedGauge = "strict_1d_induced_mean_motion";
end
