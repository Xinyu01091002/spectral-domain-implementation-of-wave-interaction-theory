function regression_mf12_three_wave_kinematics(case_dir)
% Verify an isolated n+m+p harmonic against the finite-depth free-surface solution.
% Supply case_dir to export the verified MATLAB fields for Python/C++ comparison.
matlab_dir = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(matlab_dir,'irregularWavesMF12','Source'));

g = 9.81;
h = 1.8;
z = -0.37;
t = 0.43;
bins = [1 0; 2 1; 3 -2];
k = 0.4 * bins;
a = [0.12; 0.09; 0.08];
b = [0.03; -0.04; 0.02];
L = 2*pi/0.4;
N = 48;

% One-sided complex amplitudes from the third-order kinematic and dynamic
% boundary conditions at z=0, with phase exp(i*(k*x-omega*t)).
eta_ref = 0.0017126023208509824 + 0.00012306124461204673i;
phi0_ref = -0.00016582623137774725 + 0.00230774838667365i;
contact_ref = 0.0006364066910202784 - 0.00885665978336554i;

coeffs = mf12_spectral_coefficients(3,g,h,a,b,k(:,1),k(:,2),0,0);
[eta,psi,X,Y] = mf12_spectral_surface(coeffs,L,L,N,N,t);
actual = cell(1,9);
[actual{:}] = mf12_spectral_kinematics(coeffs,L,L,N,N,z,t);
omega = coeffs.omega_npmpp(1);
K = sum(k,1);
q = hypot(K(1),K(2));
phase = exp(1i*(K(1)*X + K(2)*Y - omega*t));
harmonic = @(field) 2*sum(field.*conj(phase),'all')/N^2;
phi = phi0_ref * cosh(q*(h+z))/cosh(q*h);
phi_z = q*tanh(q*(h+z))*phi;
ref = [1i*K(1)*phi, 1i*K(2)*phi, phi_z, 1i*omega*phi, phi];
surface_err = max(abs([harmonic(eta)-eta_ref, harmonic(psi)-phi0_ref-contact_ref]));
fft_err = max(abs(cellfun(harmonic,actual(1:5))-ref));
assert(max(surface_err,fft_err) < 2e-12,'Incorrect distinct-triad harmonic');

% With only one distinct triad it is the last term in the pointwise sum.
% Zeroing it lets us check its increments to drag and acceleration separately.
coeffs.F_npmpp(:) = 0;
without = cell(1,9);
[without{:}] = mf12_spectral_kinematics(coeffs,L,L,N,N,z,t);
u3 = real(ref(1)*phase);
v3 = real(ref(2)*phase);
speed3 = hypot(u3,v3);
derived = {u3.*speed3, v3.*speed3, zeros(size(X)), zeros(size(X))};
for j = 1:2
    derived{2+j} = K(j)*omega*real(phi*phase) ...
        - K(j)*K(1)*actual{1}.*real(phi*phase) ...
        - K(j)*K(2)*actual{2}.*real(phi*phase) ...
        + K(j)*actual{3}.*real(1i*phi_z*phase);
end
point_err = max(cellfun(@(on,off,target) max(abs(on-off-target),[],'all'), ...
    actual(6:9),without(6:9),derived));
assert(point_err < 2e-12,'Incorrect pointwise distinct-triad contribution');

% Exercise full signed triad storage as well as the superharmonic-only path.
full = mf12_direct_coefficients(3,g,h,a,b,k(:,1),k(:,2),0,0);
full.third_order_subharmonic_mode = 'include';
direct = cell(1,9);
signed = cell(1,9);
[direct{:}] = kinematicsMF12(3,full,X,Y,z,t);
[signed{:}] = mf12_spectral_kinematics(full,L,L,N,N,z,t);
direct_err = max(abs(cellfun(harmonic,direct(1:5))-ref));
signed_err = max(cellfun(@(d,s) max(abs(d-s),[],'all'),direct,signed));
assert(max(direct_err,signed_err) < 2e-12,'Incorrect full signed-triad reconstruction');
fprintf('MF12 three-wave max absolute errors: surface %.3g, FFT %.3g, pointwise increments %.3g, direct %.3g, full signed %.3g\n', ...
    surface_err,fft_err,point_err,direct_err,signed_err);

if nargin > 0
    if ~isfolder(case_dir), mkdir(case_dir); end
    data = {a,b,k(:,1),k(:,2)};
    manifest.case_id = 'three_wave_kinematics';
    manifest.description = 'Isolated distinct third-order sum harmonic on the FFT grid';
    manifest.purpose = 'regression';
    manifest.inputs = struct('order',3,'g',g,'h',h,'Ux',0,'Uy',0, ...
        'Lx',L,'Ly',L,'Nx',N,'Ny',N,'t',t,'z_kinematics',z,'subharmonic_mode','skip');
    input_names = {'a','b','kx','ky'};
    for j = 1:numel(input_names)
        name = input_names{j};
        manifest.arrays.(name) = [name,'.csv'];
        writematrix(data{j},fullfile(case_dir,manifest.arrays.(name)));
    end
    names = {'eta','phi','x','y','u','v','w','p','phi_vol','uV','vV','a_x','a_y'};
    data = [{eta,psi,X(1,:).',Y(:,1)},actual];
    for j = 1:numel(names)
        name = names{j};
        manifest.reference.arrays.(name) = ['ref_',name,'.csv'];
        writematrix(data{j},fullfile(case_dir,manifest.reference.arrays.(name)));
        if ~ismember(name,{'x','y'})
            manifest.tolerances.([name,'_max_abs_err']) = 2e-12;
        end
    end
    f = fopen(fullfile(case_dir,'case.json'),'w');
    fprintf(f,'%s\n',jsonencode(manifest,PrettyPrint=true));
    fclose(f);
end
end
