#!/usr/bin/env python3
"""Plot particle energy as a function of time."""

from argparse import ArgumentParser
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


ENERGY_COLUMNS = {
    "total": "E_kin",
    "e_kin": "E_kin",
    "e_par": "E_par",
    "e_perp": "E_perp",
    "e_drift": "E_drift",
}
JOULES_PER_KEV = 1.602176634e-16


def load_energy_evolution(filename, energy_name="total"):
    """Load id, step, time and the selected energy from the Fortran file."""
    if not filename.exists():
        raise FileNotFoundError(
            f"No encontré {filename}. Ejecutá la simulación con "
            "write_trajectories = .true."
        )

    requested_column = ENERGY_COLUMNS[energy_name]
    header = None
    for line in filename.read_text(encoding="utf-8").splitlines():
        if line.lstrip().startswith("#"):
            columns = line.lstrip()[1:].split()
            if columns[:3] == ["id", "step", "time"]:
                header = columns
                break

    if header is None:
        raise ValueError(
            f"{filename} no contiene una cabecera válida. Se esperaba "
            "'# id step time E_kin ...'."
        )
    if requested_column not in header:
        available = ", ".join(header[3:]) or "ninguna"
        raise ValueError(
            f"{filename} no contiene {requested_column}. Energías disponibles: {available}"
        )

    numeric_lines = [
        line for line in filename.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    values = np.fromstring("\n".join(numeric_lines), sep=" ")
    column_count = len(header)
    if column_count < 4 or values.size % column_count != 0:
        raise ValueError(
            f"{filename} no contiene registros completos de {column_count} columnas."
        )
    data = values.reshape((-1, column_count))

    particle_id = data[:, 0].astype(int)
    step = data[:, 1].astype(int)
    time = data[:, 2]
    energy = data[:, header.index(requested_column)] / JOULES_PER_KEV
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
    energy_name="total",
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

    energy_label = ENERGY_COLUMNS[energy_name]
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
    ax.set_ylabel(rf"${energy_label}$ [keV]")
    ax.set_title(f"Evolución temporal de {energy_label}")
    ax.grid(True, linestyle="--", alpha=0.35)
    if len(plotted_ids) <= 15:
        ax.legend()
    fig.tight_layout()
    all_figure = output_directory / f"{prefix}_{energy_name}_vs_time_all.png"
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
    ax.set_ylabel(rf"${energy_label}$ [keV]")
    ax.set_title(f"Evolución de {energy_label}: partícula {selected_id}")
    ax.grid(True, linestyle="--", alpha=0.35)
    fig.tight_layout()
    selected_figure = output_directory / f"{prefix}_{energy_name}_vs_time_id_{selected_id}.png"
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
    parser.add_argument(
        "--energy",
        type=str.lower,
        choices=sorted(ENERGY_COLUMNS),
        default="total",
        help="Energía: total (= E_kin), e_kin, e_par, e_perp o e_drift.",
    )
    args = parser.parse_args()

    input_directory = args.input_directory
    plot_directory = args.plot_directory or input_directory
    energy_file = input_directory / f"{args.prefix}_energy_v_time.dat"
    particle_id, _step, time, energy = load_energy_evolution(
        energy_file, energy_name=args.energy
    )
    figures = plot_energy_evolution(
        particle_id,
        time,
        energy,
        plot_directory,
        args.prefix,
        selected_id=args.selected_id,
        max_tracks=args.max_tracks,
        energy_name=args.energy,
    )

    print(f"Partículas encontradas: {len(np.unique(particle_id))}")
    print(f"Muestras leídas: {len(energy)}")
    for figure in figures:
        print(f"Figura guardada: {figure}")


if __name__ == "__main__":
    main()