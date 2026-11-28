import argparse

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.optimize import minimize


# Coordinates are chosen to match the sketch: the square is one spring length
# on a side, the fifth cage particle is the right-hand point, and the sixth
# cage particle is inserted at the centre of the square.
HOST0 = np.array([
    [0.0, 0.0],       # 0: upper-left corner
    [1.0, 0.0],       # 1: upper-right corner
    [0.0, -1.0],      # 2: lower-left corner
    [1.0, -1.0],      # 3: lower-right corner
    [1.8, -0.5],      # 4: right-hand point
    [0.5, -0.5],      # 5: added centre cage particle
])

# The original diagonal is split through the added centre particle.  The
# centre particle is connected to the upper-left, lower-left, and lower-right
# corners, as shown in the supplied sketch.
EDGES = [
    (0, 1), (0, 2), (2, 3), (1, 3),
    (0, 5), (2, 5), (3, 5),
    (1, 4), (3, 4),
]
REST = np.array([np.linalg.norm(HOST0[i] - HOST0[j]) for i, j in EDGES])

COUPLING = 0.15
RED_L_SPOT = np.array([0.70, -0.30])
RED_R_SPOT = np.array([1.27, -0.50])
R0_VALUES = np.array([0.5127, 0.4891, 0.1982, 0.4898, 0.4288, 0.2250])
UNDISTORTED_COLOR = "#1b1b1b"
L_COLOR = "#b46232"
R_COLOR = "#4b8f61"
ADDITIONAL_COLOR = "#2f80ed"
ADDITIONAL_EDGE = "#123b6d"

def unpack(q):
    pos = np.zeros((6, 2))
    pos[1] = [q[0], 0.0]
    pos[2] = q[1:3]
    pos[3] = q[3:5]
    pos[4] = q[5:7]
    pos[5] = q[7:9]
    return pos, q[9:11]


def pack(pos, particle):
    return np.r_[pos[1, 0], pos[2], pos[3], pos[4], pos[5], particle]


def energy_gradient_hessian(q, coupling, r0_values):
    """Energy, gradient, and Hessian after removing rigid motions.

    Host 0 is fixed at the origin and host 1 is constrained to the x axis,
    while its x coordinate remains free.  This is a gauge choice, not a
    physical clamp: all relative coordinates can relax.
    """
    pos, particle = unpack(q)
    gradient_full = np.zeros(14)
    hessian_full = np.zeros((14, 14))
    energy = 0.0

    # Hooke-law cage springs, with k=1.
    for (i, j), rest_length in zip(EDGES, REST):
        d = pos[i] - pos[j]
        length = np.linalg.norm(d)
        unit = d / length
        spring_gradient = (length - rest_length) * unit
        spring_hessian = (
            (1.0 - rest_length / length) * np.eye(2)
            + (rest_length / length) * np.outer(unit, unit)
        )
        i0, j0 = 2 * i, 2 * j
        energy += 0.5 * (length - rest_length) ** 2
        gradient_full[i0:i0 + 2] += spring_gradient
        gradient_full[j0:j0 + 2] -= spring_gradient
        hessian_full[i0:i0 + 2, i0:i0 + 2] += spring_hessian
        hessian_full[j0:j0 + 2, j0:j0 + 2] += spring_hessian
        hessian_full[i0:i0 + 2, j0:j0 + 2] -= spring_hessian
        hessian_full[j0:j0 + 2, i0:i0 + 2] -= spring_hessian

    # Attractive Lennard-Jones interaction with every cage particle.  Each
    # host particle may have its own pair-specific minimum r0_i, but the same
    # set of six values is used in both illustrated configurations:
    # V_i(r)=coupling*((r0_i/r)^12-2*(r0_i/r)^6).
    r0_values = np.broadcast_to(np.asarray(r0_values, dtype=float), (6,))
    for i, r0 in enumerate(r0_values):
        d = pos[i] - particle
        distance = np.linalg.norm(d)
        z = r0 / distance
        energy += coupling * (z ** 12 - 2.0 * z ** 6)

        vprime = 12.0 * coupling * (
            r0 ** 6 / distance ** 7 - r0 ** 12 / distance ** 13
        )
        vdoubleprime = 12.0 * coupling * (
            -7.0 * r0 ** 6 / distance ** 8
            + 13.0 * r0 ** 12 / distance ** 14
        )
        interaction_gradient = vprime * d / distance
        interaction_hessian = (
            (vprime / distance) * np.eye(2)
            + (vdoubleprime / distance ** 2 - vprime / distance ** 3)
            * np.outer(d, d)
        )
        i0, p0 = 2 * i, 12
        gradient_full[i0:i0 + 2] += interaction_gradient
        gradient_full[p0:p0 + 2] -= interaction_gradient
        hessian_full[i0:i0 + 2, i0:i0 + 2] += interaction_hessian
        hessian_full[p0:p0 + 2, p0:p0 + 2] += interaction_hessian
        hessian_full[i0:i0 + 2, p0:p0 + 2] -= interaction_hessian
        hessian_full[p0:p0 + 2, i0:i0 + 2] -= interaction_hessian

    # q=[x1,x2,y2,x3,y3,x4,y4,x5,y5,px,py].
    q_indices = [2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]
    gradient = gradient_full[q_indices]
    hessian = hessian_full[np.ix_(q_indices, q_indices)]
    return energy, gradient, hessian


def solve_from_spot(red_spot, r0_values, coupling=1e-4):
    """Relax from the red-particle location shown in the sketch."""
    q0 = pack(HOST0, np.asarray(red_spot, dtype=float))
    result = minimize(
        lambda q: (
            energy_gradient_hessian(q, coupling, r0_values)[0],
            energy_gradient_hessian(q, coupling, r0_values)[1],
        ),
        q0,
        jac=True,
        method="BFGS",
        options={"gtol": 1e-11, "maxiter": 5000},
    )
    residual = np.linalg.norm(
        energy_gradient_hessian(result.x, coupling, r0_values)[1]
    )
    if residual > 1e-7:
        raise RuntimeError(
            f"Initial relaxation failed: {result.message}; residual={residual}"
        )
    return result.x


def follow_branch(red_spot, r0_values, targets):
    """Continue one stable branch through the requested coupling values."""
    q = solve_from_spot(red_spot, r0_values)
    current = 1e-4
    solutions = {}
    for target in targets:
        nsteps = max(2, int(np.ceil((target - current) / 0.0005)))
        for coupling in np.linspace(current, target, nsteps + 1)[1:]:
            # Minimize the total energy at each small coupling increment.
            # This is more robust than solving the force equations directly
            # when a pair-specific LJ minimum makes the Hessian ill-scaled.
            result = minimize(
                lambda x: (
                    energy_gradient_hessian(x, coupling, r0_values)[0],
                    energy_gradient_hessian(x, coupling, r0_values)[1],
                ),
                q,
                jac=True,
                method="BFGS",
                options={"gtol": 1e-10, "maxiter": 3000},
            )
            residual = np.linalg.norm(
                energy_gradient_hessian(result.x, coupling, r0_values)[1]
            )
            if residual > 1e-7:
                raise RuntimeError(
                    f"Continuation failed at coupling={coupling}: "
                    f"{result.message}; residual={residual}"
                )
            q = result.x
        pos, particle = unpack(q)
        energy, gradient, hessian = energy_gradient_hessian(q, target, r0_values)
        eigenvalues = np.linalg.eigvalsh(hessian)
        # Best-fit infinitesimal affine strain tensor of the relaxed cage.
        # Translation is removed by centering both configurations; the
        # symmetric part removes the first-order rigid rotation.
        reference_centered = HOST0 - HOST0.mean(axis=0)
        relaxed_centered = pos - pos.mean(axis=0)
        deformation = (
            relaxed_centered.T @ reference_centered
            @ np.linalg.inv(reference_centered.T @ reference_centered)
        )
        strain_tensor = 0.5 * (
            deformation + deformation.T
        ) - np.eye(2)
        strain_values, strain_vectors = np.linalg.eigh(strain_tensor)
        order = np.argsort(np.abs(strain_values))[::-1]

        solutions[target] = {
            "pos": pos.copy(),
            "particle": particle.copy(),
            "energy": energy,
            "gradient_norm": np.linalg.norm(gradient),
            "min_eigenvalue": eigenvalues[0],
            "max_host_displacement": np.max(
                np.linalg.norm(pos - HOST0, axis=1)
            ),
            "strain_tensor": strain_tensor,
            "principal_strains": strain_values[order],
            "principal_vectors": strain_vectors[:, order],
        }
        current = target
    return solutions


def draw_configuration(ax, solution, configuration_color):
    ax.set_aspect("equal")
    ax.set_xlim(-0.55, 2.55)
    ax.set_ylim(-1.28, 0.22)
    ax.axis("off")

    pos = solution["pos"]
    particle = solution["particle"]

    # Undistorted cage: open circles and dashed bonds.
    for i, j in EDGES:
        ax.plot(
            [HOST0[i, 0], HOST0[j, 0]],
            [HOST0[i, 1], HOST0[j, 1]],
            color=UNDISTORTED_COLOR, lw=1.0, ls=(0, (3, 3)), zorder=1,
        )
    ax.scatter(
        HOST0[:, 0], HOST0[:, 1], s=100, facecolors="white",
        edgecolors=UNDISTORTED_COLOR, linewidths=1.2, zorder=2,
    )

    # Relaxed cage: all cage particles and springs are solved, including the
    # added centre particle.
    for i, j in EDGES:
        ax.plot(
            [pos[i, 0], pos[j, 0]], [pos[i, 1], pos[j, 1]],
            color=configuration_color, lw=1.8, zorder=3,
        )
    ax.scatter(
        pos[:, 0], pos[:, 1], s=92, facecolors=configuration_color,
        edgecolors="#1b1b1b", linewidths=1.0, zorder=5,
    )

    # Displacement arrows are drawn on top so they remain visible.
    for before, after in zip(HOST0, pos):
        if np.linalg.norm(after - before) > 2e-6:
            ax.annotate(
                "", xy=after, xytext=before,
                arrowprops=dict(
                    arrowstyle="->", color=configuration_color, lw=1.0,
                    mutation_scale=8, shrinkA=0, shrinkB=0,
                ), zorder=6,
            )

    # Principal axes of the best-fit strain tensor.  Their directions are the
    # eigenvectors; their half-lengths are proportional to |principal strain|.
    axis_center = np.array([2.18, -0.50])
    principal_strains = solution["principal_strains"]
    principal_vectors = solution["principal_vectors"]
    axis_scale = 1.5
    for strain_value, direction, linewidth in zip(
        principal_strains, principal_vectors.T, [2.5, 1.8]
    ):
        half_length = axis_scale * abs(strain_value)
        endpoint = axis_center + half_length * direction
        opposite = axis_center - half_length * direction
        ax.plot(
            [opposite[0], endpoint[0]], [opposite[1], endpoint[1]],
            color=configuration_color, lw=linewidth,
            solid_capstyle="round", zorder=6,
        )

    # The filled blue circle is the relaxed additional particle position.
    ax.scatter(
        particle[0], particle[1], s=125, facecolors=ADDITIONAL_COLOR,
        edgecolors=ADDITIONAL_EDGE, linewidths=1.1, zorder=7,
    )


def draw_undistorted_cage(ax):
    """Draw the reference cage without the additional particle."""
    ax.set_aspect("equal")
    ax.set_xlim(-0.55, 2.55)
    ax.set_ylim(-1.28, 0.22)
    ax.axis("off")

    for i, j in EDGES:
        ax.plot(
            [HOST0[i, 0], HOST0[j, 0]],
            [HOST0[i, 1], HOST0[j, 1]],
            color=UNDISTORTED_COLOR, lw=2.2, zorder=1,
        )
    ax.scatter(
        HOST0[:, 0], HOST0[:, 1], s=120, facecolors=UNDISTORTED_COLOR,
        edgecolors=UNDISTORTED_COLOR, linewidths=1.2, zorder=2,
    )


def make_figure(output_stem="lj_cage_with_center_particle"):
    # One fixed, pair-specific LJ minimum is assigned to each cage particle.
    # The same six values are used for both L and R; only the relaxed
    # position of the additional particle differs between the branches.
    targets = [COUPLING]
    left = follow_branch(RED_L_SPOT, R0_VALUES, targets)
    right = follow_branch(RED_R_SPOT, R0_VALUES, targets)

    fig, axes = plt.subplots(
        1, 2, figsize=(8.6, 4.35), sharex=True, sharey=True,
        gridspec_kw={"wspace": 0.08},
    )
    fig.patch.set_facecolor("white")

    coupling = targets[0]
    draw_configuration(axes[0], left[coupling], L_COLOR)
    draw_configuration(axes[1], right[coupling], R_COLOR)
    axes[0].set_title("L", fontsize=17, pad=7)
    axes[1].set_title("R", fontsize=17, pad=7)

    handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="white",
               markeredgecolor=UNDISTORTED_COLOR, markersize=8,
               label="undistorted cage"),
        Line2D([0], [0], marker="o", color=L_COLOR, markerfacecolor=L_COLOR,
               markeredgecolor="#1b1b1b", markersize=8,
               label="L configuration and axes"),
        Line2D([0], [0], marker="o", color=R_COLOR, markerfacecolor=R_COLOR,
               markeredgecolor="#1b1b1b", markersize=8,
               label="R configuration and axes"),
        Line2D([0], [0], marker="o", color="none",
               markerfacecolor=ADDITIONAL_COLOR,
               markeredgecolor=ADDITIONAL_EDGE, markersize=8,
               label="relaxed additional particle"),
        Line2D([0], [0], color="#555555", lw=1.2,
               label="host displacement"),
    ]
    fig.legend(
        handles=handles, loc="lower center", ncol=3, frameon=False,
        fontsize=9.5, bbox_to_anchor=(0.5, 0.012),
        handlelength=1.7, columnspacing=1.2, labelspacing=0.35,
    )
    fig.subplots_adjust(left=0.025, right=0.995, top=0.87, bottom=0.22)

    fig.savefig(f"{output_stem}.png", dpi=350, facecolor="white")
    fig.savefig(f"{output_stem}.pdf", facecolor="white")

    print(f"Generated {output_stem}.png and .pdf")
    print("L branch")
    for coupling in targets:
        s = left[coupling]
        print(coupling, s["particle"], s["max_host_displacement"],
              s["min_eigenvalue"], s["gradient_norm"])
    print("R branch")
    for coupling in targets:
        s = right[coupling]
        print(coupling, s["particle"], s["max_host_displacement"],
              s["min_eigenvalue"], s["gradient_norm"])


def make_reference_figure(output_stem="lj_cage_with_undistorted_reference"):
    """Make a sketch-like figure with the undistorted cage above L and R."""
    targets = [COUPLING]
    left = follow_branch(RED_L_SPOT, R0_VALUES, targets)
    right = follow_branch(RED_R_SPOT, R0_VALUES, targets)
    coupling = targets[0]

    fig = plt.figure(figsize=(8.6, 6.35))
    fig.patch.set_facecolor("white")
    grid = fig.add_gridspec(
        2, 2, height_ratios=[0.86, 1.0], hspace=0.16, wspace=0.08,
    )
    reference_ax = fig.add_subplot(grid[0, :])
    left_ax = fig.add_subplot(grid[1, 0])
    right_ax = fig.add_subplot(grid[1, 1], sharex=left_ax, sharey=left_ax)

    draw_undistorted_cage(reference_ax)
    reference_ax.set_title("undistorted cage", fontsize=15, pad=7)
    draw_configuration(left_ax, left[coupling], L_COLOR)
    draw_configuration(right_ax, right[coupling], R_COLOR)
    left_ax.set_title("L", fontsize=17, pad=7)
    right_ax.set_title("R", fontsize=17, pad=7)

    handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="white",
               markeredgecolor=UNDISTORTED_COLOR, markersize=8,
               label="undistorted cage"),
        Line2D([0], [0], marker="o", color=L_COLOR, markerfacecolor=L_COLOR,
               markeredgecolor="#1b1b1b", markersize=8,
               label="L configuration and axes"),
        Line2D([0], [0], marker="o", color=R_COLOR, markerfacecolor=R_COLOR,
               markeredgecolor="#1b1b1b", markersize=8,
               label="R configuration and axes"),
        Line2D([0], [0], marker="o", color="none",
               markerfacecolor=ADDITIONAL_COLOR,
               markeredgecolor=ADDITIONAL_EDGE, markersize=8,
               label="relaxed additional particle"),
        Line2D([0], [0], color="#555555", lw=1.2,
               label="host displacement"),
    ]
    fig.legend(
        handles=handles, loc="lower center", ncol=3, frameon=False,
        fontsize=9.5, bbox_to_anchor=(0.5, 0.012),
        handlelength=1.7, columnspacing=1.2, labelspacing=0.35,
    )
    fig.subplots_adjust(left=0.025, right=0.995, top=0.90, bottom=0.19)

    fig.savefig(f"{output_stem}.png", dpi=350, facecolor="white")
    fig.savefig(f"{output_stem}.pdf", facecolor="white")
    print(f"Generated {output_stem}.png and .pdf")


def make_intermediate_comparison_figure():
    """Compare the fully relaxed branches at four nearby couplings."""
    targets = [0.176, 0.177, 0.178, 0.179]
    left = follow_branch(RED_L_SPOT, R0_VALUES, targets)
    right = follow_branch(RED_R_SPOT, R0_VALUES, targets)

    fig, axes = plt.subplots(
        4, 2, figsize=(8.6, 12.0), sharex=True, sharey=True,
        gridspec_kw={"wspace": 0.08, "hspace": 0.42},
    )
    fig.patch.set_facecolor("white")

    for row, coupling in enumerate(targets):
        draw_configuration(axes[row, 0], left[coupling], L_COLOR)
        draw_configuration(axes[row, 1], right[coupling], R_COLOR)
        axes[row, 0].set_title(
            f"L  (A={coupling:.3f})", fontsize=14, pad=4,
        )
        axes[row, 1].set_title(
            f"R  (A={coupling:.3f})", fontsize=14, pad=4,
        )

    handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="white",
               markeredgecolor=UNDISTORTED_COLOR, markersize=8,
               label="undistorted cage"),
        Line2D([0], [0], marker="o", color=L_COLOR, markerfacecolor=L_COLOR,
               markeredgecolor="#1b1b1b", markersize=8,
               label="L configuration and axes"),
        Line2D([0], [0], marker="o", color=R_COLOR, markerfacecolor=R_COLOR,
               markeredgecolor="#1b1b1b", markersize=8,
               label="R configuration and axes"),
        Line2D([0], [0], marker="o", color="none",
               markerfacecolor=ADDITIONAL_COLOR,
               markeredgecolor=ADDITIONAL_EDGE, markersize=8,
               label="relaxed additional particle"),
        Line2D([0], [0], color="#555555", lw=1.2,
               label="host displacement"),
    ]
    fig.legend(
        handles=handles, loc="lower center", ncol=3, frameon=False,
        fontsize=9.5, bbox_to_anchor=(0.5, 0.012),
        handlelength=1.7, columnspacing=1.2, labelspacing=0.35,
    )
    fig.subplots_adjust(left=0.025, right=0.995, top=0.95, bottom=0.09)

    fig.savefig("lj_cage_intermediate_couplings.png", dpi=350,
                facecolor="white")
    fig.savefig("lj_cage_intermediate_couplings.pdf", facecolor="white")
    print("Generated lj_cage_intermediate_couplings.png and .pdf")
    for coupling in targets:
        l = left[coupling]
        r = right[coupling]
        print(
            f"A={coupling:.3f}: "
            f"L particle={l['particle']}, L max displacement="
            f"{l['max_host_displacement']:.6f}; "
            f"R particle={r['particle']}, R max displacement="
            f"{r['max_host_displacement']:.6f}"
        )


def main():
    global COUPLING, R0_VALUES
    parser = argparse.ArgumentParser(
        description=(
            "Generate the relaxed Hooke-law cage figures with an "
            "attractive Lennard-Jones particle."
        )
    )
    parser.add_argument(
        "--coupling", type=float, default=COUPLING,
        help="Lennard-Jones coupling A (default: 0.15)",
    )
    parser.add_argument(
        "--uniform-r0", type=float, default=None,
        help=(
            "Use this common LJ minimum separation for all six cage "
            "particles; default keeps the particle-specific values."
        ),
    )
    parser.add_argument(
        "--r0-values", type=float, nargs=6, default=None,
        metavar=("R0_0", "R0_1", "R0_2", "R0_3", "R0_4", "R0_5"),
        help=(
            "Use six particle-specific LJ minimum separations in cage "
            "particle order; overrides --uniform-r0."
        ),
    )
    args = parser.parse_args()

    COUPLING = args.coupling
    if args.r0_values is not None:
        R0_VALUES = np.array(args.r0_values, dtype=float)
        r0_tag = "_r0simple"
    elif args.uniform_r0 is not None:
        R0_VALUES = np.full(6, args.uniform_r0, dtype=float)
        r0_tag = f"_r{args.uniform_r0:g}"
    else:
        r0_tag = ""
    tag = f"A{args.coupling:g}{r0_tag}"
    make_figure(f"lj_cage_with_center_particle_{tag}")
    make_reference_figure(f"lj_cage_with_undistorted_reference_{tag}")


if __name__ == "__main__":
    main()
