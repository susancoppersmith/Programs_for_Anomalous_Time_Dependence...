"""Run the supplied Figure 2 program without changing its data or plotting choices."""
from pathlib import Path
import os
import subprocess
import sys


def main():
    here = Path(__file__).resolve().parent
    env = dict(os.environ, MPLBACKEND="Agg")
    subprocess.run([sys.executable, str(here / "generate_figures.py")],
                   cwd=here, env=env, check=True)


if __name__ == "__main__":
    main()
