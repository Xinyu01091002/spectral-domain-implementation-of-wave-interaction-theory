# Retained Third-Order Difference-Frequency Target Waves

`mf12_spectral_surface` now accepts an optional `coeffs.target_free` collection. This collection represents independently prescribed instantaneous third-order difference-frequency free waves. It is separate from the primary MF12 input spectrum and is added only during the final spectral accumulation.

## Interface

```matlab
targetFree.kx = [...];
targetFree.ky = [...];
targetFree.hC = [...];
targetFree.hS = [...];
% Optional independent canonical surface-potential coordinates:
targetFree.pC = [...];
targetFree.pS = [...];
coeffs = mf12_set_target_free_modes(coeffs, targetFree);
[eta, phiS] = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t);
```

The elevation convention is

$$
\eta_H=h_C\cos(\omega t-\boldsymbol{k}\cdot\boldsymbol{x})
+h_S\sin(\omega t-\boldsymbol{k}\cdot\boldsymbol{x}).
$$

With $\omega_1=\sqrt{gk\tanh(kh)}$, the code uses the same surface-potential convention as the primary linear MF12 components,

$$
\mu=-\frac{\omega_1}{k}\coth(kh),
$$

$$
\phi_H=\mu\left[h_C\sin(\omega t-\boldsymbol{k}\cdot\boldsymbol{x})
-h_S\cos(\omega t-\boldsymbol{k}\cdot\boldsymbol{x})\right].
$$

If `targetFree.pC/pS` are omitted, `phi_H` uses the linear multiplier above.  If both are supplied, they instead prescribe

$$
\phi_H=p_C\sin(\omega t-\boldsymbol{k}\cdot\boldsymbol{x})
-p_S\cos(\omega t-\boldsymbol{k}\cdot\boldsymbol{x}).
$$

This is needed when an instantaneous nonlinear surface pair has a third-order potential correction that is not the linear free-wave partner of its elevation correction. If `targetFree.omega` is omitted, the phase frequency is calculated from the linear finite-depth dispersion relation including the uniform current.

## Relation to `third_order_subharmonic_mode`

The existing `include` mode retains the carrier-only, phase-locked MF12 third-order difference transfers. They can become non-uniform for a narrow-band wave group.

For a retained-coordinate instantaneous reconstruction, select `skip` for those phase-locked transfers and then attach any prescribed `target_free` spectrum. An empty `target_free` collection is the no-independent-target (fixed-target) choice.

This interface does not yet derive the finite regular canonical contribution $R$ of the third-order target component. It supplies the missing independent free-wave degree of freedom and avoids inventing it with a small-detuning denominator.

## Checks

```powershell
matlab -batch "run('matlab/tests/regression_target_free_wave.m')"
matlab -batch "run('matlab/verification/verify_gaussian_wavegroup_target_free_third_subharmonic.m')"
```
