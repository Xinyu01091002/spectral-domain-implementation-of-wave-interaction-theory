# MSVC FFTW validation on a 513x513 MF12 surface case

## Scope

This check validates the FFTW backend on a non-power-of-two grid without
changing the requested Fourier lattice.  It covers the third-order,
300-component `benchmark_dense_300_c300_N513` surface-only case.  Constant-z
kinematics are intentionally excluded from these timings.

## Environment

- MSVC 19.50.35728, Visual Studio 2026 Build Tools
- CMake Release build using the NMake generator
- FFTW 3.3.10 from vcpkg, x64-windows AVX2 build
- FFTW runtime string: `fftw-3.3.10-avx2-avx2_128`
- OpenMP enabled with `OMP_NUM_THREADS=8`
- MATLAB R2022b reference
- five measured repeats and three warmups for FFTW C++ and MATLAB

## Numerical result

The MATLAB surface reference was regenerated for the exact 513x513 case and
verified with the MSVC+FFTW executable.

| field | max absolute error | relative L2 error | RMS error |
|---|---:|---:|---:|
| eta | 1.059e-12 | 7.303e-14 | 6.408e-14 |
| phi | 1.560e-11 | 7.246e-14 | 1.202e-12 |

The FFTW backend therefore preserves the existing machine-precision
cross-language agreement on a non-power-of-two grid.

## Timing result

| implementation | coefficient mean (s) | reconstruction mean (s) | total mean (s) | best total (s) |
|---|---:|---:|---:|---:|
| C++ internal fallback | 0.2071 | 13.5137 | 13.7208 | 13.4843 |
| C++ FFTW | 0.1986 | 0.3496 | 0.5482 | 0.5262 |
| MATLAB R2022b | 1.9486 | 2.4774 | 4.4260 | 4.3513 |

For this case, FFTW reduces C++ reconstruction time by about 38.6x and total
runtime by about 25.0x relative to the internal non-power-of-two fallback.
The resulting C++ total is about 8.1x faster than MATLAB under the matched
surface-only protocol.

## Reproduction

```powershell
C:\tools\vcpkg\vcpkg.exe install "fftw3[avx2]:x64-windows"

cmd.exe /d /s /c 'call "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\VC\Auxiliary\Build\vcvars64.bat" && cmake -S cpp -B cpp/build-msvc-fftw -G "NMake Makefiles" -DCMAKE_BUILD_TYPE=Release -DCMAKE_TOOLCHAIN_FILE=C:/tools/vcpkg/scripts/buildsystems/vcpkg.cmake -DMF12_ENABLE_OPENMP=ON -DMF12_ENABLE_FFTW=ON && cmake --build cpp/build-msvc-fftw'

$env:OMP_NUM_THREADS = "8"
cpp/build-msvc-fftw/mf12_cpp.exe benchmark <case-dir> 5 3
```

The internal fallback remains available only through an explicit
`-DMF12_ENABLE_FFTW=OFF` configuration.  This FFTW improvement does not remove
the separate per-mode physical-grid bottleneck in full constant-z kinematics.
