function coeffs = mf12_set_target_free_modes(coeffs, targetFree)
%MF12_SET_TARGET_FREE_MODES Attach independent instantaneous target free waves.
%   targetFree fields: kx, ky, hC, hS, and optionally omega.  The hC/hS
%   pair is the elevation convention hC*cos(omega*t-k.x)+hS*sin(omega*t-k.x).
%   An optional pC/pS pair prescribes the surface-potential convention
%   pC*sin(omega*t-k.x)-pS*cos(omega*t-k.x).  pC/pS must be supplied
%   together.  If omitted, the linear free-wave multiplier is used.  These
%   modes are added only during surface reconstruction and are never fed
%   back into the primary MF12 interaction calculation.

if nargin < 2 || isempty(targetFree)
    coeffs.target_free = [];
    return;
end

required = {'kx', 'ky', 'hC', 'hS'};
for q = 1:numel(required)
    assert(isfield(targetFree, required{q}), ...
        'mf12_set_target_free_modes:missingField', ...
        'targetFree is missing field %s.', required{q});
end

n = numel(targetFree.kx);
assert(numel(targetFree.ky) == n && numel(targetFree.hC) == n && numel(targetFree.hS) == n, ...
    'mf12_set_target_free_modes:sizeMismatch', ...
    'targetFree kx, ky, hC, and hS must have equal lengths.');
if isfield(targetFree, 'omega') && ~isempty(targetFree.omega)
    assert(numel(targetFree.omega) == n, ...
        'mf12_set_target_free_modes:omegaSizeMismatch', ...
        'targetFree omega must have the same length as kx.');
end
hasPC = isfield(targetFree, 'pC') && ~isempty(targetFree.pC);
hasPS = isfield(targetFree, 'pS') && ~isempty(targetFree.pS);
assert(hasPC == hasPS, ...
    'mf12_set_target_free_modes:potentialPairMismatch', ...
    'targetFree pC and pS must be supplied together or both omitted.');
if hasPC
    assert(numel(targetFree.pC) == n && numel(targetFree.pS) == n, ...
        'mf12_set_target_free_modes:potentialSizeMismatch', ...
        'targetFree pC and pS must have the same length as kx.');
end

coeffs.target_free = targetFree;
end
