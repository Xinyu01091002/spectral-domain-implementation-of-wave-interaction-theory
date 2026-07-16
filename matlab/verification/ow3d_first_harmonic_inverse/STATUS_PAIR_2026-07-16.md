# Deep-water OW3D eta/phiS pair inverse status — 2026-07-16

## Question and evidence boundary

This extension asks whether the remaining deep-water OW3D error is partly a
consequence of defining the primary coordinate from eta alone.  It uses the
complete deep-water ordered cubic surface-pair map

```text
y_eta = c + E31[c]
y_phi = L(c) + P31[c]
```

from the accepted Janssen/MF12 canonical-t0 implementation.  OW3D phase-2 and
phase-3 data never enter an inverse or a weight.  The fixed joint weights are
`[0.5,0.5]`; optimal scales remain diagnostics only.

The OW3D case has nominal `kp*h=5`.  Observed phiS is normalized with the
actual finite-depth linear dispersion,

```text
z_phi(k) = i*omega_FD(k)*phiS(k)/g,
omega_FD^2 = g*k*tanh(k*h),
```

while the cubic pair kernels remain explicitly deep-water.  This hybrid gate
isolates the cubic-coordinate question without reclassifying a known linear
finite-depth effect as a nonlinear correction.

## Executable gates

The cached ordered-triple plan agrees with the existing direct spectral pair
reconstruction to relative errors

- eta: `2.09e-16`;
- phiS: `2.36e-16`.

The independent MF12 superharmonic pair deposition agrees with an eight-phase
direct-surface extraction to

- order 2: `6.71e-15` in eta and `6.48e-15` in phiS;
- order 3: `3.65e-13` in eta and `2.98e-13` in phiS.

On a known-c synthetic pair, eta-only, phiS-only, and equal-weight joint
Picard inverses recover c to below `5e-13`.  Therefore the external result
below is not caused by an inverse or deposition regression failure.

The vectorized primary-target plan scales to the largest case used here:

| Akp | input bins | cached triples | plan build |
|---:|---:|---:|---:|
| 0.10 | 148 | 2.30e6 | 2.4–2.6 s |
| 0.12 | 165 | 3.22e6 | 3.0 s |
| 0.15 | 207 | 6.50e6 | 5.3 s |
| 0.18 | 287 | 1.78e7 | 11.1 s |

No finite-depth or deep-water kernel is rebuilt inside a Picard iteration.

## The phase-one pair mismatch is generated during evolution

For `Akp=0.10`, on the fixed band `0.5 <= k/kp <= 1.5`:

| snapshot | normalized eta/phiS pair relative L2 | coherence |
|---|---:|---:|
| initialized `t=-40 Tp` | 0.00869% | 1.000000 |
| nominal linear focus | 3.514% | 0.999384 |

At focus, the amplitude-ratio RMS is 2.49% and the phase-ratio RMS is 1.42
degrees.  The per-bin ratio oscillates strongly, whereas it is flat at the
initial snapshot.  Thus a persistent phiS unit, sign, or spatial-grid error is
not the observed cause.  The pair content develops over the forty-period
evolution.

## Complete cubic pair map explains only part of the mismatch

Using raw eta1 as c for this diagnostic gives:

| Akp | observed pair difference | model `P31-E31` | coherence | unfitted residual |
|---:|---:|---:|---:|---:|
| 0.10 | 3.52% | 0.256% | 0.075 | 99.7% |
| 0.12 | 3.55% | 0.428% | 0.126 | 99.2% |
| 0.15 | 3.70% | 0.913% | 0.270 | 96.3% |
| 0.18 | 4.38% | 1.91% | 0.552 | 84.1% |

The increasing coherence is evidence that the cubic pair map captures a
growing nonlinear component.  It does not explain most of the evolved
phase-one pair difference over this sweep.

## Joint inverse is a numerical compromise, not pair closure

The eta-only and phiS-only inverses each close their defining field.  The
equal-weight joint inverse distributes the incompatible part approximately
equally between the two fields.  Its stacked phase-one residual is about
1.75–1.82%, compared with 2.48–2.58% for either single-field route, but this is
not evidence of a better physical primary.

The coordinate displacement relative to raw eta1 is:

| Akp | eta-only | phiS-only | joint equal |
|---:|---:|---:|---:|
| 0.10 | 0.143% | 3.50% | 1.76% |
| 0.12 | 0.247% | 3.52% | 1.77% |
| 0.15 | 0.567% | 3.57% | 1.85% |
| 0.18 | 1.38% | 3.72% | 2.15% |

## Independent eta22/phi22 and eta33/phi33 validation

Complex-spectrum relative L2 errors are:

| Akp | target | raw eta1 | finite-depth C31 eta-only | deep pair eta-only | deep pair phiS-only | joint equal |
|---:|:---|---:|---:|---:|---:|---:|
| 0.10 | eta22 | 3.24% | 3.03% | 3.04% | 3.05% | 3.05% |
| 0.10 | phiS22 | 2.22% | 2.09% | 2.10% | 2.10% | 2.10% |
| 0.10 | eta33 | 6.67% | 6.30% | 6.32% | 6.34% | 6.33% |
| 0.10 | phiS33 | 4.83% | 4.48% | 4.51% | 4.52% | 4.51% |
| 0.12 | eta22 | 3.95% | 3.53% | 3.55% | 3.57% | 3.56% |
| 0.12 | phiS22 | 2.43% | 2.18% | 2.18% | 2.20% | 2.19% |
| 0.12 | eta33 | 8.19% | 7.40% | 7.45% | 7.49% | 7.47% |
| 0.12 | phiS33 | 5.58% | 4.86% | 4.89% | 4.94% | 4.91% |
| 0.15 | eta22 | 6.51% | 5.38% | 5.40% | 5.53% | 5.47% |
| 0.15 | phiS22 | 3.28% | 2.67% | 2.65% | 2.71% | 2.68% |
| 0.15 | eta33 | 14.14% | 12.10% | 12.17% | 12.41% | 12.29% |
| 0.15 | phiS33 | 9.00% | 7.08% | 7.14% | 7.36% | 7.25% |
| 0.18 | eta22 | 13.22% | 10.15% | 10.22% | 11.17% | 10.66% |
| 0.18 | phiS22 | 5.58% | 4.54% | 4.52% | 4.70% | 4.58% |
| 0.18 | eta33 | 29.82% | 24.90% | 25.03% | 26.59% | 25.76% |
| 0.18 | phiS33 | 18.87% | 14.25% | 14.37% | 15.79% | 15.04% |

The pair observables give a consistent ranking.  Joint equal never beats the
best eta-only route in these 16 comparisons, and its deterioration grows with
steepness.  The existing finite-depth C31 eta-only route is best in 14 of 16;
the deep pair eta-only route is slightly best for phiS22 at `Akp=0.15,0.18`.

## Interpretation

Comparing eta and phiS together is more informative than eta alone.  It
reveals that the evolved OW3D phase-one state is not well represented by one
unidirectional zero-section coordinate c plus the current cubic observable
map.

At linear order a pair can be decomposed schematically as

```text
c_plus  = (eta + z_phi)/2,
c_minus = (eta - z_phi)/2.
```

The equal-weight joint inverse primarily keeps the plus branch and discards
the independent mismatch branch.  That second component need not mean a
spatially backward wave; it can represent a negative-frequency/homogeneous
target-free coordinate on the same positive spatial bin.  Omitting it from a
unidirectional MF12 forward model explains why a smaller phase-one definition
residual does not yield better eta22/phi22 or eta33/phi33 predictions.

This is not a disproof of the Task-1 canonical pair or of pair-based inversion.
Task 1 is a single-wave zero-section closure.  The present external result
instead motivates a two-component pair decomposition and a direct audit of
the dynamically generated quasi-linear/target-free phase-one sector.  Other
possible contributions—finite-depth cubic pair corrections and fifth-order
phase-one content—remain unresolved and must not be conflated with the
identified two-field mismatch.

## Reproducibility

Primary commands, in order:

```matlab
regression_ow3d_deepwater_pair_kernel_plan_1d
run_ow3d_deepwater_pair_synthetic_gate
regression_ow3d_mf12_superharmonic_pair_1d
audit_ow3d_eta_phi_task1_narrowband
run_ow3d_alpha8_akp010_kd5_initial_pair_gate
audit_ow3d_eta_phi_time_pair_gate
run_ow3d_deepwater_pair_inverse_case(0.10)
run_ow3d_deepwater_pair_forward_case(0.10)
summarize_ow3d_deepwater_pair_inverse
```

Repeat the two case functions for `Akp=0.12,0.15,0.18`.  Generated CSV,
waveform, spectrum, trace, and PNG outputs remain ignored by git.
