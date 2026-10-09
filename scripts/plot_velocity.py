"""Plot the velocity components recorded by the guiding-center simulation."""

from pathlib import Path
import argparse

import matplotlib.pyplot as plt
import numpy as np

try:
    from astropy.constants import c as speed_of_light

    C_LIGHT = speed_of_light.to_value("m/s")
except ImportError:
    C_LIGHT = 299_792_458.0


def read_velocity_data(filename: Path) -> np.ndarray:
    """Load the velocity output for all tracked particles."""
    data = np.loadtxt(filename, comments="#")
    return np.atleast_2d(data)


def set_automatic_limits(
    ax: plt.Axes, curves: list[tuple[np.ndarray, str]]
) -> tuple[float, float]:
    """Set independent y limits with a small margin around the plotted data."""
    plotted_values = np.concatenate(
        [np.asarray(values, dtype=float) for values, _ in curves]
    )
    data_min = float(np.min(plotted_values))
    data_max = float(np.max(plotted_values))
    data_range = data_max - data_min
    padding = 0.05 * data_range if data_range > 0.0 else max(
        1.0, abs(data_max) * 0.05
    )
    y_min = data_min - padding
    y_max = data_max + padding
    ax.set_ylim(y_min, y_max)
    return y_min, y_max


def add_light_speed_line(ax: plt.Axes, y_min: float, y_max: float) -> None:
    """Add the light-speed reference and annotate it when outside the limits."""
    ax.axhline(
        C_LIGHT,
        color="black",
        linestyle="--",
        linewidth=1.2,
        label=f"c = {C_LIGHT:.6e} m/s",
    )
    if not y_min <= C_LIGHT <= y_max:
        ax.text(
            0.99,
            0.97,
            f"c = {C_LIGHT:.6e} m/s (fuera de escala)",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=9,
            color="black",
        )


def save_plot(
    output_dir: Path,
    title: str,
    curves: list[tuple[np.ndarray, str, str]],
    output_name: str,
    time: np.ndarray | None = None,
) -> None:
    """Save one velocity plot with automatic limits."""
    fig, ax = plt.subplots(figsize=(10, 6))
    limit_curves = [(values, label) for values, label, _ in curves]
    y_min, y_max = set_automatic_limits(ax, limit_curves)
    for values, label, color in curves:
        if time is None:
            raise ValueError("A time array is required to plot velocity curves.")
        ax.plot(time, values, label=label, color=color)
    add_light_speed_line(ax, y_min, y_max)
    ax.set_title(title)
    ax.set_xlabel("Tiempo [s]")
    ax.set_ylabel("Velocidad [m/s]")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(output_dir / output_name, dpi=150)


def plot_velocity_evolution(
    filename: Path, particle_id: int, curves_per_plot: int
) -> None:
    """Create individual plots and four multi-particle drift plot families."""
    data = read_velocity_data(filename)
    particle_data = data[data[:, 0].astype(int) == particle_id]
    if particle_data.size == 0:
        raise ValueError(f"No data found for particle id {particle_id}.")

    time = particle_data[:, 2]
    vpar = particle_data[:, 3]
    vexb = particle_data[:, 4]
    vgradb = particle_data[:, 5]
    vcurv = particle_data[:, 6]
    vperp = particle_data[:, 7]
    vtotal = particle_data[:, 8]

    figures = [
        (
            "Velocidad total",
            [(vtotal, "vtotal", "tab:blue")],
            "velocity_total.png",
        ),
        (
            "Velocidad paralela y perpendicular",
            [
                (vpar, "vpar", "tab:orange"),
                (vperp, "vperp", "tab:green"),
            ],
            "velocity_parallel_perpendicular.png",
        ),
        (
            "Velocidades de deriva",
            [
                (vexb, "vExB", "tab:red"),
                (vgradb, "vgradB", "tab:purple"),
                (vcurv, "vcurv", "tab:brown"),
            ],
            "velocity_drifts.png",
        ),
    ]

    for title, curves, output_name in figures:
        save_plot(
            filename.parent,
            f"{title} - partícula {particle_id}",
            [(values, label, color) for values, label, color in curves],
            output_name,
            time,
        )

    tracked_ids = np.unique(data[:, 0].astype(int))
    drift_definitions = [
        (4, "vExB", "velocity_exb"),
        (5, "vgradB", "velocity_gradb"),
        (6, "vcurv", "velocity_curvature"),
        (7, "vperp", "velocity_drift_perpendicular"),
    ]
    colors = plt.get_cmap("tab10").colors

    for group_number, start in enumerate(
        range(0, len(tracked_ids), curves_per_plot), start=1
    ):
        group_ids = tracked_ids[start : start + curves_per_plot]
        for column, label, filename_stem in drift_definitions:
            curves = []
            group_time = None
            for color_index, tracked_id in enumerate(group_ids):
                rows = data[data[:, 0].astype(int) == tracked_id]
                group_time = rows[:, 2]
                curves.append(
                    (
                        rows[:, column],
                        f"{label} id={tracked_id}",
                        colors[color_index % len(colors)],
                    )
                )
            save_plot(
                filename.parent,
                f"{label} de {len(group_ids)} partículas "
                f"(grupo {group_number})",
                curves,
                f"{filename_stem}_group_{group_number}.png",
                group_time,
            )

    plt.show()
    plt.close("all")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Plot velocity components for one simulated particle."
    )
    parser.add_argument(
        "--file",
        type=Path,
        default=Path("output/gc_txt_velocity_v_time.dat"),
        help="Velocity output file.",
    )
    parser.add_argument(
        "--particle-id",
        type=int,
        default=1,
        help="Particle id to plot.",
    )
    parser.add_argument(
        "--curves-per-plot",
        type=int,
        default=10,
        help="Number of tracked particles per multi-particle plot.",
    )
    args = parser.parse_args()
    if args.curves_per_plot < 1:
        parser.error("--curves-per-plot must be at least 1.")
    plot_velocity_evolution(args.file, args.particle_id, args.curves_per_plot)


if __name__ == "__main__":
    main()
