"""Run both supplied strain-dipole programs and their independent checks."""
from pathlib import Path
import os
import subprocess
import sys


def main():
    here = Path(__file__).resolve().parent
    env = dict(os.environ, MPLBACKEND="Agg")
    for script in ("make_strain_dipole_orientation_figure.py",
                   "make_three_panel_schematic.py", "check_calculation.py"):
        subprocess.run([sys.executable, str(here / script)], cwd=here, env=env, check=True)


if __name__ == "__main__":
    main()
