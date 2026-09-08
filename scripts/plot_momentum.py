#!/usr/bin/env python3
"""Plot particle energy as a function of time."""

from argparse import ArgumentParser
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def load_energy_evolution(filename):
    """Load id, step, time and energy from the Fortran output file."""
    if not filename.exists():
        raise FileNotFoundError(
            f"No encontré {filename}. Ejecutá la simulación con "
            "write_trajectories = .true."
        )

    data = np.loadtxt(filename, comments="#", ndmin=2)
    if data.shape[1] < 4:
        raise ValueError(
            f"{filename} debe tener las columnas: id step time E_kin"
        )

    particle_id = data[:, 0].astype(int)
    step = data[:, 1].astype(int)
    time = data[:, 2]
    energy = data[:, 3]
    valid = np.isfinite(time) & np.isfinite(energy)

    return particle_id[valid], step[valid], time[valid], energy[valid]


def plot_energy_evolution(
    particle_id,
    time,
    energy,
    output_directory,
    prefix,
    selected_id=None,
    max_tracks=None,
):
    """Create all-particles and selected-particle energy plots."""
    output_directory.mkdir(parents=True, exist_ok=True)
    available_ids = np.unique(particle_id)

    if selected_id is None:
        selected_id = int(available_ids[0])
    if selected_id not in available_ids:
        raise ValueError(
            f"El ID {selected_id} no aparece en el archivo. "
            f"IDs disponibles: {available_ids.tolist()}"
        )

    plotted_ids = available_ids
    if max_tracks is not None:
        plotted_ids = plotted_ids[:max_tracks]

    plt.rcParams.update({
        "font.size": 13,
        "axes.labelsize": 14,
        "axes.titlesize": 15,
        "legend.fontsize": 11,
    })

    fig, ax = plt.subplots(figsize=(9, 6))
    colors = plt.cm.turbo(np.linspace(0, 1, max(len(plotted_ids), 2)))

    for color, current_id in zip(colors, plotted_ids):
        mask = particle_id == current_id
        order = np.argsort(time[mask])
        ax.plot(
            time[mask][order],
            energy[mask][order],
            color=color,
            linewidth=1.2,
            alpha=0.8,
            label=f"ID {current_id}",
        )

    ax.set_xlabel("Tiempo [s]")
    ax.set_ylabel(r"$E_{\rm kin}$ [J]")
    ax.set_title("Evolución temporal de la energía")
    ax.grid(True, linestyle="--", alpha=0.35)
    if len(plotted_ids) <= 15:
        ax.legend()
    fig.tight_layout()
    all_figure = output_directory / f"{prefix}_energy_vs_time_all.png"
    fig.savefig(all_figure, dpi=200)
    plt.close(fig)

    selected_mask = particle_id == selected_id
    selected_order = np.argsort(time[selected_mask])
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.plot(
        time[selected_mask][selected_order],
        energy[selected_mask][selected_order],
        color="royalblue",
        linewidth=1.8,
    )
    ax.set_xlabel("Tiempo [s]")
    ax.set_ylabel(r"$E_{\rm kin}$ [J]")
    ax.set_title(f"Evolución de la energía: partícula {selected_id}")
    ax.grid(True, linestyle="--", alpha=0.35)
    fig.tight_layout()
    selected_figure = output_directory / f"{prefix}_energy_vs_time_id_{selected_id}.png"
    fig.savefig(selected_figure, dpi=200)
    plt.close(fig)

    return all_figure, selected_figure


def main():
    project_directory = Path(__file__).resolve().parents[1]
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--input-directory", type=Path, default=project_directory / "output")
    parser.add_argument("--plot-directory", type=Path, default=None)
    parser.add_argument("--prefix", default="gc_txt")
    parser.add_argument("--id", dest="selected_id", type=int, default=None)
    parser.add_argument("--max-tracks", type=int, default=15)
    args = parser.parse_args()

    input_directory = args.input_directory
    plot_directory = args.plot_directory or input_directory
    energy_file = input_directory / f"{args.prefix}_momentum_v_time.dat"
    particle_id, _step, time, energy = load_energy_evolution(energy_file)
    figures = plot_energy_evolution(
        particle_id,
        time,
        energy,
        plot_directory,
        args.prefix,
        selected_id=args.selected_id,
        max_tracks=args.max_tracks,
    )

    print(f"Partículas encontradas: {len(np.unique(particle_id))}")
    print(f"Muestras leídas: {len(energy)}")
    for figure in figures:
        print(f"Figura guardada: {figure}")


if __name__ == "__main__":
    main()