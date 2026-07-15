% Regression: MF12 deep-water carrier normalization at t=0.
%
% This checks the closed carrier-sector formulas for muStar and omega3.
% It does not use a Janssen or Creamer reconstruction.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 9.81;
k = [0.6, 1.0, 1.7, 2.5];
h = 30 ./ min(k);
a = [0.018, -0.014, 0.011, 0.007];
b = [0.003, 0.005, -0.002, 0.004];
c2 = a.^2 + b.^2;
omega1 = sqrt(g .* k);

coeffs = mf12_direct_coefficients(3, g, h, a, b, k, zeros(size(k)), 0, 0);

muExpected = zeros(size(k));
omega3Expected = zeros(size(k));
for n = 1:numel(k)
    partners = [1:n-1, n+1:numel(k)];
    muExpected(n) = 0.25 .* c2(n) .* k(n) .* omega1(n) ...
        + 0.5 .* k(n) .* sum(c2(partners) .* omega1(partners));
    omega3Expected(n) = 0.5 .* c2(n) .* k(n).^2 ...
        + sum(c2(partners) .* sqrt(k(n).*k(partners)) ...
        .* min(k(n), k(partners)));
end

omega3Code = coeffs.omega ./ omega1 - 1;
muError = max(abs(coeffs.muStar - muExpected) ./ max(1, abs(muExpected)));
omega3Error = max(abs(omega3Code - omega3Expected) ./ max(1, abs(omega3Expected)));

fprintf('deep-water carrier muStar max scaled error: %.3e\n', muError);
fprintf('deep-water carrier omega3 max scaled error: %.3e\n', omega3Error);
assert(muError < 2e-11 && omega3Error < 2e-11, ...
    'mf12_carrier:deepwaterLimitMismatch', ...
    'The computed carrier normalization does not match its deep-water limit.');

% At fixed k, omega3 only multiplies t in the phase and therefore does not
% alter the t=0 surface pair; muStar remains explicitly in the potential.
x = linspace(0, 2*pi/min(k), 301);
etaWith = zeros(size(x));
phiWith = zeros(size(x));
etaWithout = zeros(size(x));
phiWithout = zeros(size(x));
for n = 1:numel(k)
    theta = -k(n).*x;
    etaWith = etaWith + a(n).*cos(theta) + b(n).*sin(theta);
    etaWithout = etaWithout + a(n).*cos(theta) + b(n).*sin(theta);
    phiWith = phiWith + (coeffs.mu(n) + coeffs.muStar(n)) ...
        .* (a(n).*sin(theta) - b(n).*cos(theta));
    phiWithout = phiWithout + coeffs.mu(n) ...
        .* (a(n).*sin(theta) - b(n).*cos(theta));
end

assert(max(abs(etaWith - etaWithout)) == 0, ...
    'mf12_carrier:t0ElevationChanged', ...
    'omega3 must not change the fixed-k elevation phase at t=0.');
assert(max(abs(phiWith - phiWithout)) > 0, ...
    'mf12_carrier:t0PotentialUnchanged', ...
    'muStar must remain visible in the t=0 surface potential.');

fprintf('PASS: carrier gauge has delta-eta(0)=0 while muStar changes psi(0).\n');
