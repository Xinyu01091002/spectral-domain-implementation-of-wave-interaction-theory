"""Run one MATLAB benchmark synchronously on Windows."""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path


def matlab_quote(text: str) -> str:
    return "'" + text.replace("'", "''") + "'"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--matlab", required=True, type=Path)
    parser.add_argument("--case", dest="case_dir", required=True, type=Path)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--warmups", type=int, default=3)
    args = parser.parse_args()

    repo = Path(__file__).resolve().parents[1]
    case_dir = args.case_dir.resolve()
    output = case_dir / "matlab_benchmark.json"
    batch = (
        f"addpath({matlab_quote((repo / 'matlab' / 'repro').as_posix())}); "
        f"benchmark_case_from_manifest({matlab_quote(case_dir.as_posix())}, "
        f"{matlab_quote(output.as_posix())}, {args.repeats}, {args.warmups});"
    )
    completed = subprocess.run(
        [str(args.matlab), "-wait", "-batch", batch],
        cwd=repo,
        text=True,
        capture_output=True,
    )
    if completed.stdout:
        print(completed.stdout, end="")
    if completed.stderr:
        print(completed.stderr, end="")
    completed.check_returncode()
    if not output.exists():
        raise RuntimeError(f"MATLAB completed but did not create {output}")


if __name__ == "__main__":
    main()
