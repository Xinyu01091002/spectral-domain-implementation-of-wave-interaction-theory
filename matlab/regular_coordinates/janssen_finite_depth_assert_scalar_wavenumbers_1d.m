function janssen_finite_depth_assert_scalar_wavenumbers_1d(varargin)
%JANSSEN_FINITE_DEPTH_ASSERT_SCALAR_WAVENUMBERS_1D Gate scalar kernels.
%   The Stage-1 interaction chain is intentionally scalar.  In particular,
%   its six-term audit arrays are not a vectorized batch interface.

for q = 1:nargin
    value = varargin{q};
    assert(isnumeric(value) && isreal(value) && isscalar(value) && ...
        isfinite(value), ...
        'janssen_finite_depth:scalarWavenumber', ...
        'Finite-depth interaction kernels require finite scalar wavenumbers.');
end
end
