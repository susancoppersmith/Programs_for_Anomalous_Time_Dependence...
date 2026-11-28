"""Recreate all six manuscript figure packages from the bundled inputs."""
from pathlib import Path
import argparse
import os
import subprocess
import sys

FIGURES = ("1", "2", "3", "S1", "S2", "S3")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figures", nargs="*", help="Optional selection, e.g. 2 S3; default: all six")
    args = parser.parse_args()
    selected = args.figures or FIGURES
    if any(name not in FIGURES for name in selected):
        parser.error("Choose from 1, 2, 3, S1, S2, S3")
    root = Path(__file__).resolve().parent
    env = dict(os.environ, MPLBACKEND="Agg")
    for name in selected:
        script = root / f"figure_{name}" / "plot_figure.py"
        print(f"Recreating Figure {name}", flush=True)
        subprocess.run([sys.executable, str(script)], cwd=root, env=env, check=True)
    if set(selected) == set(FIGURES):
        subprocess.run([sys.executable, str(root / "verify_repository.py")],
                       cwd=root, env=env, check=True)


if __name__ == "__main__":
    main()
