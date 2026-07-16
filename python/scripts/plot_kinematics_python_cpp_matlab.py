from __future__ import annotations

import argparse
import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
PYTHON_SRC = REPO_ROOT / "python" / "src"
if str(PYTHON_SRC) not in sys.path:
    sys.path.insert(0, str(PYTHON_SRC))

from mf12_python.io import load_case  # noqa: E402
from mf12_python.spectral import run_case  # noqa: E402


FIELDS = ("u", "v", "w", "p", "phi_vol", "uV", "vV", "a_x", "a_y")
LABELS = {
    "u": "u",
    "v": "v",
    "w": "w",
    "p": "p",
    "phi_vol": "phi_vol",
    "uV": "uV",
    "vV": "vV",
    "a_x": "a_x",
    "a_y": "a_y",
}


def generated_timestamp() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")


def load_cpp_result(case_id: str, root: Path) -> dict[str, np.ndarray | dict]:
    result_dir = root / case_id
    result: dict[str, np.ndarray | dict] = {
        "x": np.loadtxt(result_dir / "x.csv", delimiter=",").reshape(-1),
        "y": np.loadtxt(result_dir / "y.csv", delimiter=",").reshape(-1),
        "meta": json.loads((result_dir / "result.json").read_text(encoding="utf-8")),
    }
    for name in FIELDS:
        result[name] = np.loadtxt(result_dir / f"{name}.csv", delimiter=",")
    return result


def finite_max_abs(values: np.ndarray) -> float:
    arr = np.asarray(values)
    finite = arr[np.isfinite(arr)]
    if finite.size == 0:
        return float("nan")
    return float(np.max(np.abs(finite)))


def matlab_quote(text: str) -> str:
    return "'" + text.replace("'", "''") + "'"


def run_command(cmd: list[str], cwd: Path | None = None) -> str:
    completed = subprocess.run(
        cmd,
        cwd=cwd or REPO_ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    return completed.stdout.strip()


def write_truncated_case(base_case: dict[str, Any], component_count: int, output_dir: Path) -> Path:
    sorted_idx = np.argsort(-np.hypot(base_case["arrays"]["a"], base_case["arrays"]["b"]))
    keep = sorted_idx[:component_count]

    case_id = f"{base_case['case_id']}_top{component_count}"
    case_dir = output_dir / case_id
    inputs_dir = case_dir / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)

    arrays_manifest: dict[str, str] = {}
    for name in ("a", "b", "kx", "ky"):
        values = np.asarray(base_case["arrays"][name], dtype=np.float64).reshape(-1)[keep]
        np.savetxt(inputs_dir / f"{name}.csv", values.reshape(-1, 1), delimiter=",")
        arrays_manifest[name] = f"inputs/{name}.csv"

    manifest = {
        "case_id": case_id,
        "description": f"Derived from {base_case['case_id']} with the top {component_count} retained components by sqrt(a^2+b^2).",
        "purpose": base_case.get("purpose", "derived"),
        "inputs": dict(base_case["inputs"]),
        "arrays": arrays_manifest,
        "reference": {
            "arrays": {
                "eta": "reference/matlab/eta.csv",
                "phi": "reference/matlab/phi.csv",
                "x": "reference/matlab/x.csv",
                "y": "reference/matlab/y.csv",
                "u": "reference/matlab/u.csv",
                "v": "reference/matlab/v.csv",
                "w": "reference/matlab/w.csv",
                "p": "reference/matlab/p.csv",
                "phi_vol": "reference/matlab/phi_vol.csv",
                "uV": "reference/matlab/uV.csv",
                "vV": "reference/matlab/vV.csv",
                "a_x": "reference/matlab/a_x.csv",
                "a_y": "reference/matlab/a_y.csv",
            },
            "metadata": "reference/matlab/result.json",
        },
        "tolerances": dict(base_case.get("tolerances", {})),
    }
    for name in FIELDS:
        manifest["tolerances"].setdefault(f"{name}_max_abs_err", 1e-6)
    (case_dir / "case.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return case_dir


def export_matlab_reference(case_dir: Path, matlab_cmd: str) -> None:
    ref_dir = case_dir / "reference" / "matlab"
    ref_dir.mkdir(parents=True, exist_ok=True)
    case_dir_posix = str(case_dir.resolve()).replace("\\", "/")
    repo_posix = str(REPO_ROOT.resolve()).replace("\\", "/")
    batch = (
        f"cd({matlab_quote(repo_posix)}); "
        f"run('matlab/setup_paths.m'); "
        f"manifest = jsondecode(fileread(fullfile({matlab_quote(case_dir_posix)}, 'case.json'))); "
        f"inp = manifest.inputs; "
        f"a = readmatrix(fullfile({matlab_quote(case_dir_posix)}, manifest.arrays.a)); "
        f"b = readmatrix(fullfile({matlab_quote(case_dir_posix)}, manifest.arrays.b)); "
        f"kx = readmatrix(fullfile({matlab_quote(case_dir_posix)}, manifest.arrays.kx)); "
        f"ky = readmatrix(fullfile({matlab_quote(case_dir_posix)}, manifest.arrays.ky)); "
        f"a = a(:).'; b = b(:).'; kx = kx(:).'; ky = ky(:).'; "
        f"coeffs = mf12_spectral_coefficients(inp.order, inp.g, inp.h, a, b, kx, ky, inp.Ux, inp.Uy, struct('enable_subharmonic', false)); "
        f"coeffs.third_order_subharmonic_mode = inp.subharmonic_mode; "
        f"[eta, phi, X, Y] = mf12_spectral_surface(coeffs, inp.Lx, inp.Ly, inp.Nx, inp.Ny, inp.t); "
        f"[u, v, w, p, phi_vol, uV, vV, a_x, a_y] = mf12_spectral_kinematics(coeffs, inp.Lx, inp.Ly, inp.Nx, inp.Ny, inp.z_kinematics, inp.t); "
        f"refDir = fullfile({matlab_quote(case_dir_posix)}, 'reference', 'matlab'); "
        f"if ~exist(refDir, 'dir'), mkdir(refDir); end; "
        f"writematrix(eta, fullfile(refDir, 'eta.csv')); "
        f"writematrix(phi, fullfile(refDir, 'phi.csv')); "
        f"writematrix(X(1,:).', fullfile(refDir, 'x.csv')); "
        f"writematrix(Y(:,1), fullfile(refDir, 'y.csv')); "
        f"writematrix(u, fullfile(refDir, 'u.csv')); "
        f"writematrix(v, fullfile(refDir, 'v.csv')); "
        f"writematrix(w, fullfile(refDir, 'w.csv')); "
        f"writematrix(p, fullfile(refDir, 'p.csv')); "
        f"writematrix(phi_vol, fullfile(refDir, 'phi_vol.csv')); "
        f"writematrix(uV, fullfile(refDir, 'uV.csv')); "
        f"writematrix(vV, fullfile(refDir, 'vV.csv')); "
        f"writematrix(a_x, fullfile(refDir, 'a_x.csv')); "
        f"writematrix(a_y, fullfile(refDir, 'a_y.csv')); "
        f"result = struct(); "
        f"result.case_id = manifest.case_id; "
        f"result.runtime = struct(); "
        f"result.metadata = struct('language', 'matlab', 'matlab_version', version, 'fft_backend', 'MATLAB ifft2', 'implementation', 'mf12_spectral_coefficients + mf12_spectral_surface + mf12_spectral_kinematics'); "
        f"fid = fopen(fullfile(refDir, 'result.json'), 'w'); fprintf(fid, '%s', jsonencode(result, 'PrettyPrint', true)); fclose(fid);"
    )
    run_command([matlab_cmd, "-batch", batch], cwd=REPO_ROOT)


def run_cpp_verify(case_dir: Path, cpp_exe: Path, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    run_command([str(cpp_exe.resolve()), "verify", str(case_dir.resolve()), str(output_dir.resolve())], cwd=REPO_ROOT)


def prepare_case(
    case_dir: str,
    max_components: int | None,
    generated_cases_root: Path,
    cpp_output_root: Path,
    matlab_cmd: str,
    cpp_exe: Path,
) -> tuple[dict, Path]:
    base_case = load_case(case_dir)
    if max_components is None:
        return base_case, Path(case_dir)

    available = int(base_case["arrays"]["a"].size)
    if max_components > available:
        raise ValueError(f"Requested {max_components} components, but {case_dir} only has {available}.")

    derived_case_dir = write_truncated_case(base_case, max_components, generated_cases_root)
    export_matlab_reference(derived_case_dir, matlab_cmd)
    run_cpp_verify(derived_case_dir, cpp_exe, cpp_output_root / derived_case_dir.name)
    return load_case(derived_case_dir), derived_case_dir


def summary_text(case: dict, py: dict, cpp: dict, ref: dict, iy_mid: int) -> str:
    lines = [
        f"case_id: {case['case_id']}",
        f"order={case['inputs']['order']}  grid={case['inputs']['Nx']}x{case['inputs']['Ny']}  z={case['inputs']['z_kinematics']:.6g} m",
        f"N_components={case['arrays']['a'].size}  domain=({case['inputs']['Lx']:.0f} m, {case['inputs']['Ly']:.0f} m)",
        f"centerline at y={ref['y'][iy_mid]:.6g} m",
        "",
        "max|implementation - MATLAB| on centerline:",
    ]
    for name in FIELDS:
        py_err = finite_max_abs(py["kinematics"][name][iy_mid, :] - ref[name][iy_mid, :])
        cpp_err = finite_max_abs(cpp[name][iy_mid, :] - ref[name][iy_mid, :])
        lines.append(f"  {name:<7} Py={py_err:.2e}   C++={cpp_err:.2e}")
    return "\n".join(lines)


def make_figure(case: dict, py: dict, cpp: dict, output_path: Path) -> None:
    ref = case["reference"]["loaded_arrays"]
    x = ref["x"].reshape(-1)
    y = ref["y"].reshape(-1)
    iy_mid = len(y) // 2

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(4, 3, figsize=(16, 14), constrained_layout=True)
    axes_flat = axes.reshape(-1)

    blue = "#0a4a8a"
    orange = "#c24a0a"
    green = "#1b7f3a"

    for idx, name in enumerate(FIELDS):
        ax = axes_flat[idx]
        matlab_line = ref[name][iy_mid, :]
        py_line = py["kinematics"][name][iy_mid, :]
        cpp_line = cpp[name][iy_mid, :]
        py_err = finite_max_abs(py_line - matlab_line)
        cpp_err = finite_max_abs(cpp_line - matlab_line)

        ax.plot(x, matlab_line, "-", color=blue, linewidth=2.1, label="MATLAB spectral")
        ax.plot(x, py_line, "--", color=orange, linewidth=1.9, label="Python spectral")
        ax.plot(x, cpp_line, ":", color=green, linewidth=2.3, label="C++ spectral")
        ax.set_title(f"{LABELS[name]}\nPy={py_err:.2e}   C++={cpp_err:.2e}")
        ax.set_xlabel("Centerline x (m)")
        ax.set_ylabel(name)
        ax.grid(True, alpha=0.25)

    info_ax = axes_flat[-1]
    info_ax.axis("off")
    info_ax.text(
        0.01,
        0.99,
        summary_text(case, py, cpp, ref, iy_mid),
        ha="left",
        va="top",
        family="monospace",
        fontsize=10,
    )

    handles, labels = axes_flat[0].get_legend_handles_labels()
    legend = fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.99), ncol=3, frameon=True, fontsize=11)
    legend.get_frame().set_edgecolor("#cccccc")
    legend.get_frame().set_linewidth(0.8)
    legend.get_frame().set_alpha(0.95)

    fig.text(0.995, 0.995, f"Generated: {generated_timestamp()}", ha="right", va="top", fontsize=9, color="#555555")
    fig.suptitle(f"Kinematics Comparison: MATLAB vs Python vs C++ ({case['case_id']})", fontsize=16)
    fig.savefig(output_path, dpi=220)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot MATLAB vs Python vs C++ MF12 constant-z kinematics centerlines")
    parser.add_argument("--case-dir", default="cross_language_comparison/cases/wavegroup_regression")
    parser.add_argument("--cpp-root", default="outputs/cross_language_comparison/verify_cpp")
    parser.add_argument("--output", default="outputs/cross_language_comparison/figures/wavegroup_regression_kinematics_python_cpp_matlab.png")
    parser.add_argument("--max-components", type=int, default=None)
    parser.add_argument("--generated-cases-root", default="outputs/cross_language_comparison/generated_cases")
    parser.add_argument("--matlab-command", default="matlab")
    parser.add_argument("--cpp-exe", default="cpp/build/mf12_cpp.exe")
    args = parser.parse_args()

    cpp_root = Path(args.cpp_root)
    generated_cases_root = Path(args.generated_cases_root)
    case, effective_case_dir = prepare_case(
        args.case_dir,
        args.max_components,
        generated_cases_root,
        cpp_root,
        args.matlab_command,
        Path(args.cpp_exe),
    )
    py = run_case(case, repeats=1, warmup=False)
    cpp = load_cpp_result(case["case_id"], cpp_root)
    output_path = Path(args.output)
    if args.max_components is not None:
        output_path = output_path.with_name(f"{effective_case_dir.name}_kinematics_python_cpp_matlab.png")
    make_figure(case, py, cpp, output_path)
    print(
        json.dumps(
            {
                "case_dir": str(Path(effective_case_dir).resolve()),
                "figure": str(output_path.resolve()),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
