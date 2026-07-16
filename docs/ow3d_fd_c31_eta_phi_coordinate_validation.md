# OW3D finite-depth C31 eta/phi coordinate validation

## 中文结论摘要

本报告完成了最初提出的完整 $\eta/\phi$ 坐标检查：分别从 OW3D 的
phase-1 水面与表面势反演 $c_\eta$ 和 $c_\phi$，比较两者，并分别重建
$\eta_1/\phi_1^S$ 与前向预测 $\eta_{22}/\phi_{22}^S$、
$\eta_{33}/\phi_{33}^S$。全过程没有使用固定等权 joint inverse，也没有用
phase-2/phase-3 数据回标 primary coordinate。

MF12 直接生成的 `step00000` 初始场中，
$\|c_\eta-c_\phi\|/\|c_\eta\|=0.0908\%$--$0.3720\%$，相干度接近 1；
但 raw phase-1 仍是 superharmonics 的最佳输入，C31 反演反而随波陡增加而
变差。演化至 `step01200` 聚焦时刻后，$c_\eta/c_\phi$ 差异约为
$3.50\%$--$3.59\%$，说明这里存在一个不能简单归于三阶坐标修正的演化后
$\eta/\phi$ 失配；与此同时，两条 inverse 路线对四个 superharmonic
observable 均系统改善，其中 $c_\eta$ 路线的误差降低约
$5.6\%$--$24.4\%$。因此结果是积极但有限的信号，不能解释为严格三阶公式
已被证明。

## Scope

This validation implements the complete first-harmonic coordinate question
without an arbitrary equal-weight joint inverse.  The two OW3D phase-one
observables are inverted independently:

$$
y_{\eta,1}=c_\eta+C_{31}^{\eta}[c_\eta],
$$

$$
z_{\phi,1}
=i\frac{\omega_0(k)}{g}\phi_1^S
=c_\phi+i\frac{\omega_0(k)}{g}C_{31}^{\phi}[c_\phi],
\qquad
\omega_0(k)=\sqrt{gk\tanh(kh)}.
$$

The complete finite-depth $C_{31}^{\phi}$ contains the Janssen/PV diagonal,
the ordered off-diagonal kernel, and the report-59 rank-one primary-potential
completion.  The nonlinear-frequency closure is encoded in that derived map;
the linear normalization is not changed to $\omega_0+\nu$.

Neither inverse reads the other field.  OW3D phase-two and phase-three data
are used only after both inverses have converged.  The three forward routes
are raw phase-one elevation, $c_\eta$, and $c_\phi$.

## Reproducible gates

- Cached eta and phi contractions agree with direct public-kernel sums at
  approximately $10^{-15}$ relative error.
- Four finite-depth completion checkpoints agree with the symbolic report to
  $2.1\times10^{-15}$ relative error; the completion matrix is numerically
  rank one and vanishes in the deep-water limit.
- A synthetic continuous-spectrum surface pair recovers the same known $c$
  independently from eta and phi.  The recovery errors are
  $8.54\times10^{-13}$ and $7.02\times10^{-13}$, while
  $\|c_\eta-c_\phi\|/\|c\|=2.98\times10^{-13}$.

## OW3D cases

All cases use $\alpha=8$, $k_ph=5$, native OW3D Fourier bins, and the approved
99.99% phase-one energy support.  No frequency interpolation or inverse
fitting to phase-two/phase-three data is used.

Two snapshots answer different questions:

- `step00000`: the MF12-generated OW3D initial condition at approximately
  $-40T_p$;
- `step01200`: the evolved focus snapshot at approximately $t=0$.

The initial sweep covers $Ak_p=0.10,0.12,0.15,0.18,0.20$.  The focus sweep
covers $Ak_p=0.10,0.12,0.15,0.18$.  The four `EP_01200.bin` inputs for
$Ak_p=0.20$ are absent, so that focus endpoint is recorded as missing rather
than inferred.

## Primary-coordinate result

At the MF12-generated initial snapshot,

$$
\frac{\|c_\eta-c_\phi\|}{\|c_\eta\|}
=0.0908\%\ \text{to}\ 0.3720\%,
$$

and the complex coherence ranges from $0.999999918$ to $0.999998621$.
The discrepancy grows approximately quadratically with steepness.  Thus the
two independently recovered coordinates are very close, but not identical at
the retained cubic-map level.

At the evolved focus snapshot, the same relative discrepancy is
$3.498\%$--$3.586\%$, with coherence $0.99936$--$0.99939$.  Its nearly
steepness-independent size and the visible alternating bin-phase pattern show
that it cannot be assigned solely to a cubic coordinate correction.  This
separates the evolved eta/phi mismatch from the much smaller initial
coordinate-map mismatch.

All inverses remain convergent.  At the highest available focus case
($Ak_p=0.18$), eta Picard needs 9 iterations and phi Picard needs 13; their
definition residuals remain below $5.4\times10^{-12}$.

At $k_ph=5$, the newly added rank-one finite-depth potential completion is
only about $10^{-6}$ of $\phi_{31}$ and $10^{-8}$ of the complete $\phi_1^S$.
This sweep therefore validates its implementation and deep-water limiting
behaviour, but is not a sensitive external test of that completion alone.

## Phase-two and phase-three result

At `step00000`, raw phase-one elevation is systematically the best primary
input for eta22/phi22 and eta33/phi33.  Applying either inverse worsens the
errors, increasingly with steepness.  This is consistent with the initial
fields having been generated directly from the MF12 input-amplitude
convention; it is negative evidence against claiming that the C31-inverted
coordinate is universally the better MF12 input.

At `step01200`, both independently inverted coordinates improve all four
forward observables at every available steepness.  Relative reductions in
complex-spectrum error are:

| observable | $c_\eta$ improvement | $c_\phi$ improvement |
|---|---:|---:|
| eta22 | 6.31% to 23.26% | 6.04% to 16.76% |
| phi22 | 5.91% to 18.72% | 5.65% to 17.14% |
| eta33 | 5.62% to 16.51% | 5.39% to 11.65% |
| phi33 | 7.11% to 24.45% | 6.81% to 17.60% |

The eta-derived coordinate is consistently, though often only slightly,
better than the phi-derived coordinate for the evolved superharmonics.  The
agreement of improvement direction across eta and phi observables is a
positive signal.  It does not prove a strict third-order formula: changing
the primary coordinate affects eta22 first at fourth order and eta33 first at
fifth order, so the result concerns how the transform organizes mixed
higher-order content in a four-phase sector.

## Reproduction

```matlab
regression_ow3d_c31_kernel_plan_fd_density_1d
regression_ow3d_c31_phi_completion_fd_density_1d
regression_ow3d_c31_eta_phi_inverse_fd_density_1d

for akp = [0.10 0.12 0.15 0.18 0.20]
    run_ow3d_fd_c31_eta_phi_coordinate_case(akp,0);
end
for akp = [0.10 0.12 0.15 0.18]
    run_ow3d_fd_c31_eta_phi_coordinate_case(akp,1200);
end
summarize_ow3d_fd_c31_eta_phi_coordinate_sweep
```

Machine-readable metrics and comparison figures are under
`matlab/verification/ow3d_first_harmonic_inverse/outputs/` in the
`fd_c31_eta_phi_coordinate_*` directories and the consolidated
`fd_c31_eta_phi_coordinate_summary` directory.
