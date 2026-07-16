# OW3D first-harmonic inverse validation

The current evidence boundary, cross-depth results, and the proposed next
deep-water canonical-pair test are recorded in
[`STATUS_2026-07-15.md`](STATUS_2026-07-15.md).  In brief, the `kp*h=5`
eta22/eta33 changes are encouraging but not conclusive, whereas the same C31
route fails the `kp*h=1` cross-depth check.  The next inverse should therefore
test the complete deep-water `(eta, phi^S)` surface pair rather than defining
the primary coordinate from eta alone.

The completed deep-water eta/phiS pair-inverse campaign is recorded in
[`STATUS_PAIR_2026-07-16.md`](STATUS_PAIR_2026-07-16.md).  The pair comparison
detects a phase-one component generated between `t=-40 Tp` and focus that is
not explained by the current zero-section cubic ordered pair map.  A fixed
equal-weight joint inverse converges, but it does not improve any of the
eta22/phiS22 or eta33/phiS33 cross-steepness comparisons over the best eta-only
route.  It is therefore retained as a diagnostic baseline, not an accepted
replacement primary coordinate.

This directory contains the external OW3D validation pipeline for the
finite-depth MF12/Janssen first-harmonic coordinate map.

The first gate is intentionally limited to four-phase separation and the
native OW3D periodic Fourier grid. It does not perform the C31 inverse.

Run from MATLAB with:

```matlab
run_ow3d_phase_gate_smoke
```

The default smoke case is `Alpha=1`, `Akp=0.10`, `kd=1`, at
`EP_01200.bin`, which is the nominal focus time `t=0` for the case initialized
at `-40 Tp` with 30 solver steps per period.

Grid policy:

- OW3D writes one ghost point on each side.
- The remaining physical grid includes a repeated periodic endpoint.
- FFTs use the 8192 unique physical samples only.
- Fourier wavenumbers are the exact bins `k_m = 2*pi*m/Lx`; no interpolation
  or window-grid FFT is used.
- `K=0` is retained only as a separately reported mean/potential-gauge value.

Diagnostic filtering policy:

- Unfiltered phase sectors and spectra remain the baseline outputs.
- A separate hard-cutoff diagnostic removes `|k|/kp > 4` from eta phase-1
  and `|k|/kp > 5` from eta phase-2; eta phase-3 and all phi sectors are
  unchanged.
- The hard-cutoff result is exported only to files whose names begin with
  `eta_hard_cutoff_`; it is not used as an inverse input.

The next single-case gate is:

```matlab
regression_ow3d_c31_kernel_plan_fd_density_1d
run_ow3d_eta22_inverse_smoke
```

It caches the amplitude-independent continuous-density C31 kernel plan,
checks a synthetic Picard round trip, then compares three eta22 fields:

- MF12 eta22 from the uncorrected OW3D phase-1 primary support;
- OW3D phase-2;
- MF12 eta22 from the inverse-corrected primary `c`.

The inverse uses only the original case-local primary bins: 286 for the
`Alpha=1`, `kp*h=1` gate and 150 for the `Alpha=8`, `kp*h=5` gate. The
agreed `|k|/kp<=5` phase-2 cutoff is applied equally to the OW3D, raw-input,
normal-C31, and sign-flipped diagnostic curves, while the unfiltered
spectra remain in the exported CSV.

The first cross-depth case is run with:

```matlab
run_ow3d_alpha8_akp010_kd5_smoke
```

This uses the case-local metadata for `Alpha=8`, `Akp=0.10`, `kp*h=5`,
including its 150-bin primary support and nominal `EP_01200` focus snapshot.

The larger-steepness deep-water-comparator gate is:

```matlab
run_ow3d_alpha8_akp015_kd5_smoke
```

It uses `Alpha=8`, `Akp=0.15`, `kp*h=5` and adds two independent primary
coordinate inverses to the raw-input and finite-depth C31 baselines:

- the analytic cubic deep-water Janssen primary-coordinate map;
- the original Creamer deep-water 1989 canonical-pair lambda flow, projected
  back onto the unchanged 150-bin OW3D primary support after four-phase
  extraction of its complete phase-1 sector.

The Creamer route is explicitly labelled as a full phase-1 lambda-flow map,
not as a strict cubic correction, because it can contain fifth and higher odd
orders. Neither deep-water comparator uses OW3D phase-2 data in its inverse;
all inferred primaries are forwarded through the same finite-depth MF12 eta22
predictor and compared on the same native OW3D bins.

Reachable-target and input-support diagnostics are run with:

```matlab
run_ow3d_c31_reachable_target_audit
run_ow3d_alpha8_akp015_kd5_input200_diagnostic
run_ow3d_alpha8_akp015_kd5_input225_diagnostic
plot_input_support_sensitivity
```

The reachable-target plan keeps the initialized 150-bin input fixed but
deposits the one-conjugate `K=k_i+k_j-k_l` map onto all 326 reachable positive
native bins. Its 176 off-support bins are an external phase-1 check and do not
fit `c`. The 200- and 225-bin cases are separately labelled sensitivity tests:
they extend only the upper input edge, use eta phase-1 for the inverse, retain
phi phase-1 as an independent linear-pair diagnostic, and never use eta22 to
define the support.

The high-steepness time/frequency and 99.99% energy audits are run with:

```matlab
audit_ow3d_time_frequency_phase2
run_ow3d_energy9999_highsteepness_batch
plot_energy9999_time_comparison
plot_phase1_support_energy_audit
```

`audit_ow3d_time_frequency_phase2` scans the three `Akp=0.12,0.15,0.18`
cases from `-8 Tp` through `+8 Tp`. It compares the nominal linear-focus
snapshot with the maximum phase-1 envelope at the design-focus location and
exports phase-2 norms in the `k>5 kp`, `5--7 kp`, and `5.5--6.5 kp` bands.
These bands test possible phase-order-six contamination without assigning a
perturbation order to the measured sector: four global phases place every
phase order congruent to two modulo four in the same separated sector.

`run_ow3d_alpha8_kd5_energy9999_case` accepts optional `step`,
`energyFraction`, and `includeDeepwaterComparators` arguments. The default
remains the nominal-focus 99.99% calculation with both deep-water
comparators. For example, the stricter input-support sensitivity check is:

```matlab
run_ow3d_alpha8_kd5_energy9999_case(0.18,1200,0.99999,false)
plot_energy_support_sensitivity
```

The energy fraction selects only the complete OW3D phase-1 sector and never
uses phase-2 data. Cached C31 plans remain keyed by the exact native input-bin
support.

The residual-order and eta33 checks are run with:

```matlab
analyze_c31_eta22_residual_order
analyze_c31_eta22_residual_dense_sweep
run_ow3d_eta33_c31_batch
summarize_ow3d_eta33_c31_times
regression_ow3d_eta33_deposition
```

The residual-order audit reports absolute and relative steepness slopes,
complex residual-spectrum coherence, and the ratio to the independently
separated OW3D phase-4 scale. The phase-4 comparison is only an order/scale
diagnostic and is not treated as an eta42 waveform.

The dense sweep uses the native-grid 99.99% phase-1 support at
`Akp=0.10:0.01:0.18` and reports both range-fitted and adjacent-point apparent
orders. It is designed to distinguish a fourth-order-sized residual from a
clean fourth-order asymptotic law; no perturbation-order label is inferred
from the fit alone.

The eta33 comparison retains the complete unfiltered phase-3 sector as a
baseline and separately applies the established QL diagnostic band
`2.5 <= k/kp <= 6` to OW3D, raw-input MF12, and C31-input MF12 equally. Phase-3
data are never used by the inverse. The regression confirms that direct
third-superharmonic deposition equals the full MF12 order-3 surface minus the
order-2 surface on the native OW3D grid.

The cross-depth external check is run with:

```matlab
run_ow3d_alpha8_finite_depth_energy_case(0.12,1,1200,0.9999,false)
run_ow3d_eta33_c31_case(fullfile(pwd,'outputs', ...
    'energy9999_alpha8_akp012_kd1_step01200'))
summarize_finite_depth_c31_comparison
audit_ow3d_c31_depth_conditioning
```

Only the available native OW3D depth families `kp*h=1` and `kp*h=5` are
accepted. The depth-conditioning audit evaluates both depths on the same
native primary bins and reports detunings without dividing by them. The fixed
eta33 band is retained for continuity, but its phase-3 energy fraction is
reported explicitly because `2.5 <= k/kp <= 6` is not depth-neutral.
