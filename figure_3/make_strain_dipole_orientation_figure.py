#!/usr/bin/env python3
"""Illustrate a low-energy state of a simple interacting two-site dipole model.

The model is deliberately explicit: fixed two-site interstitial configurations
sigma_i=+1/-1 occupy quasi-uniform sites in a thin film.  Each site has a
fixed *tensor axis*: most are tilted within a broad cone about z, while a
minority are nearly in-plane.  Site depths, in-plane positions, and axes are
slightly disordered.
The low-energy configuration in panel (a) is found by simulated annealing.

The interaction uses the Kelvin Green function of an isotropic elastic medium,
contracted with the full symmetric strain-dipole difference tensors.  It is a
generic isotropic-host model; a material-specific calculation would substitute
the appropriate anisotropic elastic Green function and measured tensors.
"""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Ellipse, Polygon


OUT = Path(__file__).resolve().parent / "outputs"
RNG = np.random.default_rng(20261009)

INK = "#17263A"
TEXT = "#40586F"
EDGE = "#5C7892"
OLD_EDGE = "#B9C4CC"
FACE = "#D9E8F2"
PLUS_FILL, PLUS_EDGE, PLUS_AXIS = "#F7D5C7", "#CA5A32", "#A84322"
MINUS_FILL, MINUS_EDGE, MINUS_AXIS = "#E7D6F1", "#7A4F9B", "#5B3277"

# Schematic film dimensions.  The deformation is visually enlarged.
L0 = np.array((3.60, 2.84, 0.30))
L1 = np.array((3.12, 2.46, 0.345))
QUENCHED_FIELD_STD = 5.0
APPLIED_FIELD_SCALE = 80.0


def raw_project(q):
    """Dimetric projection with a visually distinct z direction."""
    x, y, z = np.asarray(q, dtype=float)
    return np.array((0.51 * (x - y), 0.18 * (x + y) + 1.65 * z))


def to_2d(q, lengths):
    return raw_project(q) - raw_project(0.5 * np.asarray(lengths))


def add_line(ax, a, b, lengths, **kwargs):
    p0, p1 = to_2d(a, lengths), to_2d(b, lengths)
    ax.plot((p0[0], p1[0]), (p0[1], p1[1]), **kwargs)


def draw_slab(ax, lengths, *, colour=EDGE, linestyle="-", alpha=1.0, zorder=3):
    lx, ly, lz = lengths
    vertices = {
        (0, 0, 0): (0, 0, 0), (1, 0, 0): (lx, 0, 0),
        (1, 1, 0): (lx, ly, 0), (0, 1, 0): (0, ly, 0),
        (0, 0, 1): (0, 0, lz), (1, 0, 1): (lx, 0, lz),
        (1, 1, 1): (lx, ly, lz), (0, 1, 1): (0, ly, lz),
    }
    if linestyle == "-":
        top = ((0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))
        ax.add_patch(Polygon([to_2d(vertices[key], lengths) for key in top],
                             closed=True, facecolor=FACE, edgecolor="none",
                             alpha=0.16, zorder=0))
    edges = (
        ((0, 0, 0), (1, 0, 0)), ((1, 0, 0), (1, 1, 0)),
        ((1, 1, 0), (0, 1, 0)), ((0, 1, 0), (0, 0, 0)),
        ((0, 0, 1), (1, 0, 1)), ((1, 0, 1), (1, 1, 1)),
        ((1, 1, 1), (0, 1, 1)), ((0, 1, 1), (0, 0, 1)),
        ((0, 0, 0), (0, 0, 1)), ((1, 0, 0), (1, 0, 1)),
        ((1, 1, 0), (1, 1, 1)), ((0, 1, 0), (0, 1, 1)),
    )
    for start, end in edges:
        add_line(ax, vertices[start], vertices[end], lengths, color=colour,
                 ls=linestyle, lw=1.2, alpha=alpha, zorder=zorder)


def state_colours(sigma):
    return (PLUS_FILL, PLUS_EDGE, PLUS_AXIS) if sigma > 0 else (MINUS_FILL, MINUS_EDGE, MINUS_AXIS)


def draw_tensor_glyph(ax, fractional_position, director, sigma, lengths, *, alpha=0.95):
    """Draw a fixed uniaxial Delta-P glyph with both principal axes state-colored."""
    center = to_2d(fractional_position * lengths, lengths)
    direction = raw_project(director)
    direction /= np.linalg.norm(direction)
    transverse = np.array((-direction[1], direction[0]))
    angle = np.degrees(np.arctan2(direction[1], direction[0]))
    scale = min(lengths[0], lengths[1]) / min(L0[0], L0[1])
    major, minor = 0.078 * scale, 0.033 * scale
    fill, edge, axis = state_colours(sigma)
    ax.add_patch(Ellipse(center, width=2 * major, height=2 * minor, angle=angle,
                         facecolor=fill, edgecolor=edge, lw=1.10, alpha=alpha, zorder=5))
    for vector, half_length, linewidth in (
        (direction, 0.82 * major, 1.15),
        (transverse, 0.82 * minor, 0.90),
    ):
        p0, p1 = center - half_length * vector, center + half_length * vector
        ax.plot((p0[0], p1[0]), (p0[1], p1[1]), color=axis,
                lw=linewidth, alpha=alpha, solid_capstyle="round", zorder=6)


def make_quasiuniform_positions(rows=6, columns=6, jitter=0.19):
    """A strongly jittered grid keeps the density homogeneous without a lattice look."""
    grid_x, grid_y = np.meshgrid(np.arange(columns), np.arange(rows))
    physical = np.column_stack((grid_x.ravel(), grid_y.ravel())).astype(float)
    physical += 0.5 + RNG.uniform(-jitter, jitter, size=physical.shape)
    z_fractional = np.clip(0.50 + RNG.normal(0.0, 0.105, size=rows * columns),
                           0.28, 0.72)
    fractional = np.column_stack((
        physical[:, 0] / columns,
        physical[:, 1] / rows,
        z_fractional,
    ))
    # Put the physical thickness on the same scale as an in-plane grid spacing.
    # For the thin slab, the full z extent is only one half of that spacing.
    interaction_positions = np.column_stack((physical, 0.50 * z_fractional))
    return fractional, interaction_positions


def make_fixed_axes(count, in_plane_fraction=0.25):
    """Return fixed, headless axes: a broad z-biased backbone plus in-plane defects."""
    in_plane = np.zeros(count, dtype=bool)
    in_plane[RNG.choice(count, size=round(in_plane_fraction * count), replace=False)] = True
    azimuth = RNG.uniform(0.0, 2.0 * np.pi, size=count)
    polar = np.empty(count)
    # The backbone spans a visibly broad cone (10--45 degrees) about z, while
    # retaining a positive out-of-plane component.  A minority are in plane.
    polar[~in_plane] = RNG.uniform(np.radians(10.0), np.radians(45.0),
                                   size=(~in_plane).sum())
    polar[in_plane] = np.clip(np.pi / 2 + RNG.normal(0.0, 0.12, size=in_plane.sum()),
                              1.25, 1.89)
    axes = np.column_stack((
        np.sin(polar) * np.cos(azimuth),
        np.sin(polar) * np.sin(azimuth),
        np.cos(polar),
    ))
    return axes, in_plane


def full_delta_p_tensors(axes, transverse=-0.40, parallel=1.00):
    """Full symmetric Delta-P tensors with one major and two transverse values."""
    projectors = np.einsum("ni,nj->nij", axes, axes)
    return transverse * np.eye(3) + (parallel - transverse) * projectors


def kelvin_green_second_derivative(separation, poisson_ratio=0.30, shear_modulus=1.0):
    """Return d_j d_l G_ik(r) for the isotropic Kelvin elastic Green tensor.

    G_ik(r) = [(3-4 nu) delta_ik + rhat_i rhat_k]
              / [16 pi mu (1-nu) r].
    """
    r = np.asarray(separation, dtype=float)
    distance = np.linalg.norm(r)
    unit = r / distance
    identity = np.eye(3)
    term = (3.0 - 4.0 * poisson_ratio) * np.einsum(
        "ik,jl->ikjl", identity, 3.0 * np.outer(unit, unit) - identity)

    # Add d_j d_l (r_i r_k / r^3), written entirely in terms of rhat.
    for i in range(3):
        for k in range(3):
            for j in range(3):
                for l in range(3):
                    term[i, k, j, l] += (
                        identity[i, l] * identity[k, j]
                        + identity[k, l] * identity[i, j]
                        - 3.0 * (
                            identity[i, l] * unit[k] * unit[j]
                            + identity[k, l] * unit[i] * unit[j]
                            + identity[i, j] * unit[k] * unit[l]
                            + identity[k, j] * unit[i] * unit[l]
                            + identity[l, j] * unit[i] * unit[k]
                        )
                        + 15.0 * unit[i] * unit[k] * unit[l] * unit[j]
                    )
    prefactor = 1.0 / (16.0 * np.pi * shear_modulus * (1.0 - poisson_ratio) * distance ** 3)
    return prefactor * term


def elastic_green_coupling_matrix(physical_positions, delta_p_tensors, *, interaction_scale=30.0):
    """Pair coupling Delta-P_i : d d G(r_ij) : Delta-P_j for an isotropic host."""
    count = len(physical_positions)
    couplings = np.zeros((count, count))
    for first in range(count):
        for second in range(first + 1, count):
            kernel = kelvin_green_second_derivative(physical_positions[first] - physical_positions[second])
            value = interaction_scale * np.einsum(
                "ij,ikjl,kl->", delta_p_tensors[first], kernel, delta_p_tensors[second]
            )
            couplings[first, second] = couplings[second, first] = value
    return couplings


def energy(sigmas, couplings, fields):
    return 0.5 * sigmas @ couplings @ sigmas - fields @ sigmas


def anneal_low_energy_state(couplings, fields, restarts=32):
    """Anneal several initial states and finish by deterministic single-spin descent."""
    count = len(fields)
    best_state, best_energy = None, np.inf
    temperatures = np.geomspace(2.5, 0.012, 75)
    for _ in range(restarts):
        state = RNG.choice((-1, 1), size=count)
        for temperature in temperatures:
            for _ in range(10 * count):
                index = RNG.integers(count)
                local_field = couplings[index] @ state - fields[index]
                delta_energy = -2 * state[index] * local_field
                if delta_energy <= 0 or RNG.random() < np.exp(-delta_energy / temperature):
                    state[index] *= -1
        # Greedy single-spin descent verifies a metastable low-energy state.
        while True:
            local_fields = couplings @ state - fields
            deltas = -2 * state * local_fields
            index = np.argmin(deltas)
            if deltas[index] >= -1e-12:
                break
            state[index] *= -1
        candidate_energy = energy(state, couplings, fields)
        if candidate_energy < best_energy:
            best_state, best_energy = state.copy(), candidate_energy
    return best_state, best_energy


def draw_panel(ax, lengths, positions, axes, in_plane_axes, sigmas, panel_label, *, show_unstrained=False):
    if show_unstrained:
        draw_slab(ax, L0, colour=OLD_EDGE, linestyle=(0, (3, 3)), alpha=0.90, zorder=1)
    draw_slab(ax, lengths)
    # Draw sites from back to front for a clean thin-film illusion.
    order = np.argsort(positions[:, 0] + positions[:, 1] + 0.22 * positions[:, 2])
    for index in order:
        draw_tensor_glyph(
            ax, positions[index], axes[index], sigmas[index], lengths,
            alpha=0.38 if in_plane_axes[index] else 0.95,
        )
    ax.text(0.025, 0.95, panel_label, transform=ax.transAxes, ha="left", va="top",
            fontsize=13.5, fontweight="bold", color=INK)
    ax.set_aspect("equal")
    ax.set_xlim(-1.65, 1.65)
    ax.set_ylim(-0.90, 1.22)
    ax.axis("off")


def main():
    global RNG
    RNG = np.random.default_rng(20261009)
    OUT.mkdir(parents=True, exist_ok=True)
    mpl.rcParams.update({
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
    positions, interaction_positions = make_quasiuniform_positions()
    axes, in_plane_axes = make_fixed_axes(len(positions))
    delta_p_tensors = full_delta_p_tensors(axes)
    couplings = elastic_green_coupling_matrix(interaction_positions, delta_p_tensors)
    # Quenched local strains preserve appreciable zero-field configurational
    # disorder, while remaining small compared with the applied field below.
    local_fields = RNG.normal(0.0, QUENCHED_FIELD_STD, size=len(positions))
    low_energy_sigmas, low_energy = anneal_low_energy_state(couplings, local_fields)

    # The applied strain is much larger than the interaction and local-field scales.
    # The two fixed occupation states differ by sigma_i Delta-P_i / 2.
    applied_strain = np.diag((-1.0, -1.0, 0.12))
    applied_fields = np.einsum("nij,ij->n", delta_p_tensors, applied_strain)
    field_selected_sigmas, _ = anneal_low_energy_state(
        couplings, local_fields + APPLIED_FIELD_SCALE * applied_fields
    )

    # Preserve the numerical realization, not just rendered pictures.
    np.savez(OUT / "strain_dipole_realization.npz",
             fractional_positions=positions, interaction_positions=interaction_positions,
             axes=axes, in_plane=in_plane_axes, delta_p=delta_p_tensors,
             couplings=couplings, local_fields=local_fields,
             applied_strain=applied_strain, applied_bias=APPLIED_FIELD_SCALE * applied_fields,
             zero_field_state=low_energy_sigmas, strained_state=field_selected_sigmas)

    fig = plt.figure(figsize=(11.6, 3.95))
    fig.patch.set_facecolor("white")
    grid = fig.add_gridspec(1, 2, left=0.030, right=0.970, bottom=0.055, top=0.955, wspace=0.075)
    left, right = fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1])
    draw_panel(left, L0, positions, axes, in_plane_axes, low_energy_sigmas, "(a)")
    draw_panel(right, L1, positions, axes, in_plane_axes, field_selected_sigmas, "(b)",
               show_unstrained=True)

    stem = OUT / "strain_dipoles_biaxial_compression"
    for extension, dpi in ((".png", 360), (".pdf", None), (".svg", None)):
        options = dict(bbox_inches="tight", facecolor="white")
        if dpi is not None:
            options["dpi"] = dpi
        fig.savefig(stem.with_suffix(extension), **options)
    plt.close(fig)

    # A small reproducibility record printed only when the code is run directly.
    print(f"Zero-field energy (model units) = {low_energy:.6f}; sites = {len(positions)}")


if __name__ == "__main__":
    main()
