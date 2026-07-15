function result = janssen_fd_zakharov_trivial_regular_1d( ...
    kTarget, kAction, g, h)
%JANSSEN_FD_ZAKHAROV_TRIVIAL_REGULAR_1D Zero-mean-flow trivial kernel.
%   Return the regular Stokes part 2H+R of T(k_i,k_j,k_i,k_j).
%   At the exact collision, Janssen Z^(2) terms 1 and 3 are the two
%   zero-difference mean-motion products.  The remaining Z^(2) terms and
%   W^(2) are finite without a limiting prescription:
%
%     T_regular = -2 sum(Zterms([2 4 5 6])) + W^(2).
%
%   This is the primary-frequency kernel consistent with a periodic
%   surface potential, zero uniform current, and zero mean surface level.
%   It deliberately excludes the strict-1-D modulated mean-flow contact
%   term retained by JANSSEN_FD_ZAKHAROV_DIAGONAL_CROSS_1D.

assert(all(isfinite([kTarget, kAction])) && ...
    all([kTarget, kAction] > 0) && kTarget ~= kAction, ...
    'janssen_fd_trivial_regular:scope', ...
    'Distinct positive finite unidirectional wavenumbers are required.');
assert(isscalar(g) && isfinite(g) && g > 0 && ...
    isscalar(h) && isreal(h) && h > 0 && ~isnan(h), ...
    'janssen_fd_trivial_regular:parameters', ...
    'g and h must be positive scalars.');

[~, zTerms] = janssen_finite_depth_z2_1d( ...
    kTarget, kAction, kTarget, kAction, g, h);
[wValue, wTerms] = janssen_finite_depth_w2_1d( ...
    kTarget, kAction, kTarget, kAction, g, h);
regularZTerms = zTerms([2, 4, 5, 6]);
assert(all(isfinite(regularZTerms)) && isfinite(wValue), ...
    'janssen_fd_trivial_regular:nonfinite', ...
    'The nominally regular collision terms are not finite.');

result.value = -2 .* sum(regularZTerms) + wValue;
result.zRegular = -2 .* sum(regularZTerms);
result.zRegularTerms = regularZTerms;
result.w2 = wValue;
result.w2Terms = wTerms;
result.kTarget = kTarget;
result.kAction = kAction;
result.depth = h;
result.gauge = "periodic_zero_mean_level_zero_uniform_current";
result.meanMotionTermsIncluded = false;
result.definition = "regular_2H_plus_R";
end
