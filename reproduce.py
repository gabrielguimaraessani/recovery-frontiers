"""Verify the snapshot and reproduce the recovery frontiers preprint.

Computations run in a temporary directory. PDF output is written to build/,
preserving the distributed files and their checksums.
"""

from pathlib import Path
import argparse
import csv
import hashlib
import math
import os
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
SCRIPTS = [
    "multiple",
    "sweep",
    "resonance",
    "mismatch",
    "changes",
    "positivefit",
    "sharing",
]
COUNTS = {
    "multiple": 72,
    "sweep": 168,
    "resonance": 15,
    "mismatch": 128,
    "changes": 159,
    "positivefit": 12,
    "sharing": 18,
}
FLOAT_COLS = {"mismatch": 4}


def verify_files():
    entries = (HERE / "SHA256SUMS").read_text().splitlines()
    for line in entries:
        expected, name = line.split("  ", 1)
        if hashlib.sha256((HERE / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Checksum mismatch for {name}")
    print(f"Verified {len(entries)} files.", flush=True)


def read(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.reader(f))


def compare(root, name):
    ref = read(HERE / (name + ".csv"))
    new = read(root / (name + ".csv"))
    assert len(new) == len(ref) == COUNTS[name] + 1
    assert new[0] == ref[0]
    for i, (ra, rb) in enumerate(zip(ref[1:], new[1:]), 2):
        assert len(ra) == len(rb) == len(ref[0])
        for j, (a, b) in enumerate(zip(ra, rb)):
            if a == b:
                continue
            if j >= FLOAT_COLS.get(name, len(ra)):
                if math.isclose(float(a), float(b), rel_tol=2e-7, abs_tol=1e-8):
                    continue
            raise ValueError((name, i, j, a, b))
    mode = (
        "exact file"
        if (HERE / (name + ".csv")).read_bytes()
        == (root / (name + ".csv")).read_bytes()
        else "values within policy"
    )
    print(f"{name}: {len(new)-1} rows, {mode}.", flush=True)


def run(pdf):
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        env = dict(
            os.environ,
            MPLBACKEND="Agg",
            MPLCONFIGDIR=str(root / "config"),
            PYTHONOPTIMIZE="0",
        )
        for name in SCRIPTS:
            subprocess.run(
                [sys.executable, "-B", str(HERE / (name + "_check.py"))],
                cwd=root,
                env=env,
                check=True,
            )
        for name in COUNTS:
            compare(root, name)
        subprocess.run(
            [sys.executable, "-B", str(HERE / "figures.py")],
            cwd=root,
            env=env,
            check=True,
        )
        for figure in ("overview", "masks"):
            assert (root / (figure + ".pdf")).read_bytes().startswith(b"%PDF-")
        if pdf:
            for src in HERE.glob("*.tex"):
                shutil.copyfile(src, root / src.name)
            for paper in ("recovery-frontiers",):
                for _ in range(2):
                    result = subprocess.run(
                        [
                            "pdflatex",
                            "-halt-on-error",
                            "-interaction=nonstopmode",
                            paper + ".tex",
                        ],
                        cwd=root,
                        env=env,
                        stdout=subprocess.PIPE,
                        stderr=subprocess.STDOUT,
                        text=True,
                        errors="replace",
                    )
                    if result.returncode:
                        raise RuntimeError(result.stdout[-2200:])
                log = (root / (paper + ".log")).read_text(errors="replace")
                for issue in (
                    "Overfull",
                    "Underfull",
                    "undefined",
                    "Warning",
                    "multiply defined",
                    "Missing character",
                    "Rerun to get",
                ):
                    if issue in log:
                        raise RuntimeError(f"LaTeX issue ({issue}):\n{log[-8000:]}")
                out = HERE / "build"
                out.mkdir(exist_ok=True)
                shutil.copyfile(root / (paper + ".pdf"), out / (paper + ".pdf"))
                for figure in ("overview", "masks"):
                    shutil.copyfile(root / (figure + ".pdf"), out / (figure + ".pdf"))
                print("Rebuilt:", paper)
    print("All checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--pdf", action="store_true", help="Also compile the PDF twice."
    )
    parser.add_argument(
        "--hashes-only",
        action="store_true",
        help="Check only the distributed snapshot.",
    )
    parser.add_argument(
        "--edited",
        action="store_true",
        help="Skip snapshot hashes after local source edits.",
    )
    args = parser.parse_args()
    if not args.edited:
        verify_files()
    if not args.hashes_only:
        run(args.pdf)
