"""Recreate S3 at the supplied defaults and export its numerical model results."""
from pathlib import Path
import json
import os
import runpy
import subprocess
import sys


def main():
    here = Path(__file__).resolve().parent
    output = here / "outputs"
    output.mkdir(exist_ok=True)
    source = here / "make_lj_cage_with_center_particle.py"
    env = dict(os.environ, MPLBACKEND="Agg")
    # The original program writes to its working directory. Keep its source
    # unchanged and use a controlled output directory instead.
    subprocess.run([sys.executable, str(source)], cwd=output, env=env, check=True)
    import matplotlib
    matplotlib.use("Agg")
    import numpy as np
    model = runpy.run_path(str(source), run_name="cage_model")
    coupling = model["COUPLING"]
    r0 = model["R0_VALUES"]
    result = {
        "description": "Calculated model states, not experimental measurements",
        "coupling": coupling, "r0_values": r0.tolist(),
        "host_reference_positions": model["HOST0"].tolist(),
        "spring_edges": model["EDGES"], "spring_rest_lengths": model["REST"].tolist(),
        "spring_constant": 1.0,
        "initial_L_position": model["RED_L_SPOT"].tolist(),
        "initial_R_position": model["RED_R_SPOT"].tolist(),
        "states": {},
    }
    for label in ("L", "R"):
        state = model["follow_branch"](model[f"RED_{label}_SPOT"], r0, [coupling])[coupling]
        if state["gradient_norm"] > 1e-7 or state["min_eigenvalue"] <= 0:
            raise ValueError(f"Unstable or unconverged {label} state")
        result["states"][label] = {key: value.tolist() if isinstance(value, np.ndarray) else float(value)
                                   for key, value in state.items()}
    (output / "cage_results.json").write_text(json.dumps(result, indent=2) + "\n")
    print("PASS: S3 L and R states converged and have positive gauge-fixed Hessians")


if __name__ == "__main__":
    main()
