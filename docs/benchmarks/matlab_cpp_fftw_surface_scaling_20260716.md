# MATLAB vs C++/FFTW surface-only scaling

## Scope

This benchmark tests whether the previously observed MATLAB-to-C++ speedup is
stable beyond one 300-component, 513x513 case. It covers the third-order,
superharmonic-only MF12 free-surface path (`eta` and `phi`); volume kinematics
are excluded.

- CPU: Intel Core i7-12700, 12 cores / 20 logical processors
- MATLAB: R2022b
- C++: MSVC Release build, FFTW 3.3.10 AVX2, OpenMP with 8 threads
- Inputs: energetic subsets of `benchmark_dense_300`
- Matrix: 50, 150, and 300 retained components at 256x256, 513x513, and
  1024x1024
- Protocol: three warmups followed by five measured repeats
- Timing boundary: coefficient generation plus surface reconstruction; input
  loading and result-file output are excluded in both languages

The representative 300-component, 513x513 output was already checked against
MATLAB at approximately 1e-13 relative L2 error; see
`fftw_msvc_513_validation_20260716.md`.

## Results

| components | grid | MATLAB total (s) | C++ total (s) | MATLAB / C++ |
|---:|---:|---:|---:|---:|
| 50 | 256 | 0.0377 | 0.0073 | 5.16x |
| 50 | 513 | 0.0470 | 0.0190 | 2.48x |
| 50 | 1024 | 0.0590 | 0.0670 | 0.88x |
| 150 | 256 | 0.5884 | 0.0701 | 8.39x |
| 150 | 513 | 0.5353 | 0.0847 | 6.32x |
| 150 | 1024 | 0.5404 | 0.1461 | 3.70x |
| 300 | 256 | 4.8315 | 0.5862 | 8.24x |
| 300 | 513 | 4.7652 | 0.4837 | 9.85x |
| 300 | 1024 | 4.8321 | 0.5759 | 8.39x |

Coefficient generation alone is consistently 8.6x to 12.1x faster in C++
across all nine points. Its cost is controlled mainly by the number of retained
components, especially the `choose(N,3)` all-distinct third-order branch, and is
nearly independent of the reconstruction grid.

The total speedup is less uniform because FFT and grid allocation dominate when
the component count is small. At 50 components and 1024x1024, MATLAB is about
1.14x faster overall. The current C++ path creates and destroys two FFTW plans
and copies FFT buffers on every reconstruction, so persistent FFTW plans and
reusable aligned buffers are the clearest remaining optimization for this
low-component, large-grid regime.

## Thread check

For the 300-component, 513x513 case, a separate C++ sweep gave:

| OpenMP threads | coefficient (s) | total (s) |
|---:|---:|---:|
| 1 | 0.3157 | 0.6326 |
| 2 | 0.2785 | 0.5900 |
| 4 | 0.2418 | 0.5762 |
| 8 | 0.1853 | 0.5054 |
| 16 | 0.1693 | 0.5399 |

Eight threads improve total C++ time by only about 1.25x relative to one
thread. Even the one-thread C++ result is about 7.5x faster than the matched
MATLAB mean. The main advantage therefore comes from compiled scalar kernels,
pair caching, direct frequency-bin deposition, and avoiding MATLAB's large
temporary contribution arrays; it is not primarily an OpenMP effect. Sixteen
threads reduce coefficient time further but worsen total time, so eight is the
better setting on this machine for the complete surface calculation.

## Conclusion

The fixed claim "C++ is eight times faster than MATLAB" is not general. A more
defensible conclusion is:

> For this third-order MF12 surface implementation, C++/FFTW is consistently
> much faster once the retained spectrum contains 150-300 components. At 300
> components the measured speedup is 8.2x-9.9x across 256, 513, and 1024 grids.
> For small component counts on large grids, FFT overhead becomes dominant and
> MATLAB can be competitive or faster.

This conclusion is valid for the tested Windows toolchain, deterministic input
spectrum, and surface-only workflow. A publication-level performance claim
would additionally require another CPU/toolchain, multiple spectral shapes,
and raw per-repeat timing distributions.

## Reproduction

```powershell
$env:OMP_NUM_THREADS = "8"
python cross_language_comparison/run_speed_sweep.py `
  --base-case cross_language_comparison/cases/benchmark_dense_300 `
  --component-counts 50,150,300 `
  --grid-sizes 256,513,1024 `
  --repeats 5 --warmup `
  --languages matlab,cpp `
  --cpp-exe cpp/build-msvc-fftw/mf12_cpp.exe
```
