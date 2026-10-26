import argparse
import io
from pathlib import Path
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
import numpy as np

R_T = 6.378e6
INJECTION_COLOR = "red"


def select_plot_field(Bx, By, Bz, Bmag, Ex, Ey, Ez, Emag, background_field, magnetic_quantity):
    if background_field == "B":
        magnetic_values = {
            "magnitude": (Bmag, r"$|B|\ [T]$"),
            "x": (Bx, r"$B_x\ [T]$"),
            "y": (By, r"$B_y\ [T]$"),
            "z": (Bz, r"$B_z\ [T]$"),
        }
        values, label = magnetic_values[magnetic_quantity]
        return values, "Oranges" if magnetic_quantity == "magnitude" else "RdBu_r", label
    if background_field == "E":
        electric_values = {
            "magnitude": (Emag, r"$|E|\ [V\ m^{-1}]$"),
            "x": (Ex, r"$E_x\ [V\ m^{-1}]$"),
            "y": (Ey, r"$E_y\ [V\ m^{-1}]$"),
            "z": (Ez, r"$E_z\ [V\ m^{-1}]$"),
        }
        values, label = electric_values[magnetic_quantity]
        return values, "viridis" if magnetic_quantity == "magnitude" else "PiYG", label
    return None, None, None


def visible_fields_label(show_magnetic, show_electric):
    if show_magnetic and show_electric:
        return "B + E"
    if show_magnetic:
        return "B"
    if show_electric:
        return "E"
    return "sin campos"


def find_field_files(fields_dir: Path):
    fields_dir = Path(fields_dir)
    if not fields_dir.exists():
        return []
    files = [
        p for p in fields_dir.iterdir()
        if p.is_file() and p.suffix.lower() in {".txt", ".dat", ".csv"}
    ]
    return sorted(files, key=lambda p: p.name.lower())


def resolve_field_path(path_arg):
    project_root = Path(__file__).resolve().parent.parent
    candidate = Path(path_arg)
    if candidate.is_absolute():
        return candidate

    search_paths = [
        project_root / candidate,
        project_root / "fields" / candidate,
        candidate,
    ]
    for p in search_paths:
        if p.exists():
            return p

    return project_root / "fields" / candidate


def load_fields(data_file: Path):
    # El formato original de Fortran puede escribir exponentes extremos sin
    # la E, por ejemplo "3.72-317". Tambien aceptamos exponentes D/d.
    import re

    raw_text = data_file.read_text(encoding="utf-8")
    data_lines = [
        line for line in raw_text.splitlines()
        if line.strip() and not line.lstrip().startswith(("#", "!"))
    ]
    joined = "\n".join(data_lines)
    joined = joined.replace("D", "E").replace("d", "e")
    joined = re.sub(
        r"(?P<mantissa>(?:\d+\.\d*|\d+|\.\d+))(?P<exponent>[+-]\d{3})(?=\s|$)",
        r"\g<mantissa>E\g<exponent>",
        joined,
    )

    data = np.loadtxt(io.StringIO(joined))
    if data.size == 0:
        raise ValueError(f"No se leyeron datos numericos en {data_file}")

    for ncols in (9, 11):
        if data.size % ncols == 0:
            return data.reshape((-1, ncols))

    raise ValueError(
        f"Formato inesperado en {data_file}: se esperaban multiplos de 9 o 11 columnas, "
        f"pero se leyeron {data.size} valores."
    )


def parse_field_line(line):
    values = line.replace("D", "E").replace("d", "e").split()
    if not values or values[0].startswith(("#", "!")):
        return None
    if len(values) not in (9, 11):
        raise ValueError(f"Fila de campo con {len(values)} columnas; se esperaban 9 u 11.")
    return np.asarray([float(value) for value in values], dtype=float)


def scan_field_axes(data_file):
    """Obtiene los ejes sin cargar el archivo completo en memoria.

    GURIS escribe x como índice más rápido, después y y finalmente z.
    """
    first_block = []
    nrows = 0
    ncols = None
    first_z = None
    with data_file.open("r", encoding="utf-8") as stream:
        for line_number, line in enumerate(stream, start=1):
            if not line.strip() or line.lstrip().startswith(("#", "!")):
                continue
            nrows += 1
            parts = line.replace("D", "E").replace("d", "e").split()
            if ncols is None:
                ncols = len(parts)
            if first_z is None:
                first_z = float(parts[2])
            if float(parts[2]) == first_z:
                first_block.append((float(parts[0]), float(parts[1]), float(parts[2])))

    if ncols is None or not first_block:
        raise ValueError(f"No se leyeron datos numéricos en {data_file}")

    x_coords = np.array(sorted({row[0] for row in first_block}))
    y_coords = np.array(sorted({row[1] for row in first_block}))
    rows_per_z = x_coords.size * y_coords.size
    if nrows % rows_per_z != 0:
        raise ValueError(
            f"La grilla no tiene bloques completos: {nrows} filas para "
            f"bloques de {rows_per_z} puntos."
        )
    z_coords = []
    data_row = 0
    with data_file.open("r", encoding="utf-8") as stream:
        for line in stream:
            if not line.strip() or line.lstrip().startswith(("#", "!")):
                continue
            if data_row % rows_per_z == 0:
                z_coords.append(float(line.replace("D", "E").replace("d", "e").split()[2]))
            data_row += 1
    return x_coords, y_coords, np.array(z_coords), ncols


def load_xz_slice(data_file, y_index, y_value, x_coords, y_coords, z_coords, ncols):
    """Carga sólo el corte XZ seleccionado, evitando reservar la grilla completa."""
    nx, nz = x_coords.size, z_coords.size
    x_index = {value: index for index, value in enumerate(x_coords)}
    z_index = {value: index for index, value in enumerate(z_coords)}
    arrays = [np.empty((nz, nx), dtype=float) for _ in range(11)]
    rows_loaded = 0

    rows_per_z = nx * y_coords.size
    target_start = y_index * nx
    target_stop = target_start + nx

    with data_file.open("r", encoding="utf-8") as stream:
        data_row = 0
        for line in stream:
            if not line.strip() or line.lstrip().startswith(("#", "!")):
                continue
            row_in_z = data_row % rows_per_z
            data_row += 1
            if not target_start <= row_in_z < target_stop:
                continue
            row = parse_field_line(line)
            ix = x_index[row[0]]
            iz = z_index[row[2]]
            bx, by, bz = row[3:6]
            if ncols == 9:
                ex, ey, ez = row[6:9]
                bmag = np.sqrt(bx**2 + by**2 + bz**2)
                emag = np.sqrt(ex**2 + ey**2 + ez**2)
            else:
                bmag = row[6]
                ex, ey, ez = row[7:10]
                emag = row[10]
            arrays[0][iz, ix] = row[0]
            arrays[1][iz, ix] = y_value
            arrays[2][iz, ix] = row[2]
            arrays[3][iz, ix] = bx
            arrays[4][iz, ix] = by
            arrays[5][iz, ix] = bz
            arrays[6][iz, ix] = ex
            arrays[7][iz, ix] = ey
            arrays[8][iz, ix] = ez
            arrays[9][iz, ix] = bmag
            arrays[10][iz, ix] = emag
            rows_loaded += 1

    if rows_loaded != nx * nz:
        raise ValueError(
            f"El corte XZ tiene {rows_loaded} filas; se esperaban {nx * nz}."
        )
    return arrays


def extract_field_components(data):
    if data.shape[1] == 9:
        x_raw, y_raw, z_raw = data[:, 0], data[:, 1], data[:, 2]
        bx_raw, by_raw, bz_raw = data[:, 3], data[:, 4], data[:, 5]
        ex_raw, ey_raw, ez_raw = data[:, 6], data[:, 7], data[:, 8]
        bmag_raw = np.sqrt(bx_raw**2 + by_raw**2 + bz_raw**2)
        emag_raw = np.sqrt(ex_raw**2 + ey_raw**2 + ez_raw**2)
        return x_raw, y_raw, z_raw, bx_raw, by_raw, bz_raw, ex_raw, ey_raw, ez_raw, bmag_raw, emag_raw

    if data.shape[1] == 11:
        x_raw, y_raw, z_raw = data[:, 0], data[:, 1], data[:, 2]
        bx_raw, by_raw, bz_raw = data[:, 3], data[:, 4], data[:, 5]
        bmag_raw = data[:, 6]
        ex_raw, ey_raw, ez_raw = data[:, 7], data[:, 8], data[:, 9]
        emag_raw = data[:, 10]
        return x_raw, y_raw, z_raw, bx_raw, by_raw, bz_raw, ex_raw, ey_raw, ez_raw, bmag_raw, emag_raw

    raise ValueError(f"Formato no soportado: {data.shape[1]} columnas.")


def choose_norm(values, signed=False):
    if signed:
        limit = float(np.nanmax(np.abs(values)))
        limit = max(limit, np.finfo(float).eps)
        return mcolors.TwoSlopeNorm(vcenter=0.0, vmin=-limit, vmax=limit)
    positive = values[values > 0]
    if positive.size > 0:
        vmax = float(np.nanmax(values))
        return mcolors.LogNorm(vmin=float(np.nanmin(positive)), vmax=vmax)
    vmin = float(np.nanmin(values))
    vmax = float(np.nanmax(values))
    if np.isclose(vmin, vmax):
        vmin = vmax - 1.0
    return mcolors.Normalize(vmin=vmin, vmax=vmax)


def nearest_index(coords, target):
    return int(np.argmin(np.abs(coords - target)))


def add_injection_region(
    ax,
    plane,
    x_coords,
    y_coords,
    z_coords,
    scale,
    radius,
    zmin,
    zmax,
):
    """Dibuja la región cilíndrica usada para inicializar partículas."""
    x_center = 0.5 * (np.min(x_coords) + np.max(x_coords)) / scale
    y_center = 0.5 * (np.min(y_coords) + np.max(y_coords)) / scale
    radius_display = radius / scale
    zmin_display = zmin / scale
    zmax_display = zmax / scale
    region_artist = None

    if plane == "xy":
        z_cut = float(np.asarray(z_coords))
        if zmin <= z_cut <= zmax:
            region_artist = Circle(
                    (x_center, y_center), radius_display,
                    fill=False, edgecolor=INJECTION_COLOR,
                    linewidth=1.0, linestyle="--",
                    label="Región de inicialización",
                )
            ax.add_patch(
                region_artist
            )
    elif plane == "xz":
        region_artist = Rectangle(
                (x_center - radius_display, zmin_display),
                2.0 * radius_display, zmax_display - zmin_display,
                fill=False, edgecolor=INJECTION_COLOR,
                linewidth=1.0, linestyle="--",
                label="Región de inicialización",
            )
        ax.add_patch(region_artist)
    elif plane == "yz":
        region_artist = Rectangle(
                (y_center - radius_display, zmin_display),
                2.0 * radius_display, zmax_display - zmin_display,
                fill=False, edgecolor=INJECTION_COLOR,
                linewidth=1.0, linestyle="--",
                label="Región de inicialización",
            )
        ax.add_patch(region_artist)
    if region_artist is not None:
        ax.legend(loc="best")


def save_figure(fig, output_dir, plane, field_name, quantity):
    output_dir.mkdir(parents=True, exist_ok=True)
    output_path = output_dir / f"field_{field_name}_{plane}_{quantity}.png"
    fig.savefig(output_path, dpi=180, bbox_inches="tight")
    print(f"Figura guardada: {output_path}")


def plot_separate_slice(
    plane,
    arrays,
    fixed_index,
    fixed_coordinate,
    args,
    output_dir,
):
    X_display, Y_display, Z_display, Bx, By, Bz, Ex, Ey, Ez, Bmag, Emag = arrays
    fields = [
        ("magnetic", "B", args.magnetic_quantity, args.magnetic_field),
        ("electric", "E", args.electric_quantity, args.electric_field),
    ]

    for field_name, background_field, quantity, enabled in fields:
        if not enabled:
            continue
        # El corte XZ tiene una extension vertical mucho mayor que la
        # horizontal; un lienzo apaisado hace que el eje x domine visualmente.
        figure_size = (6, 8) if plane == "xz" else (12, 6)
        fig, ax = plt.subplots(figsize=figure_size)
        if plane == "xy":
            mesh, label = plot_slice_xy(
                ax, X_display, Y_display, Bx, By, Bz, Ex, Ey, Ez,
                Bmag, Emag, fixed_index, fixed_coordinate, args.unit_label,
                not args.no_earth, field_name == "magnetic", field_name == "electric",
                quantity, background_field,
            )
            injection_coordinate = Z_display[fixed_index, 0, 0]
        elif plane == "xz":
            mesh, label = plot_slice_xz(
                ax, X_display, Z_display, Bx, By, Bz, Ex, Ey, Ez,
                Bmag, Emag, fixed_index, fixed_coordinate, args.unit_label,
                not args.no_earth, field_name == "magnetic", field_name == "electric",
                quantity, background_field,
            )
            injection_coordinate = None
        else:
            mesh, label = plot_slice_yz(
                ax, Y_display, Z_display, Bx, By, Bz, Ex, Ey, Ez,
                Bmag, Emag, fixed_index, fixed_coordinate, args.unit_label,
                not args.no_earth, field_name == "magnetic", field_name == "electric",
                quantity, background_field,
            )
            injection_coordinate = None

        if args.show_injection_region:
            if plane == "xy":
                add_injection_region(
                    ax, plane, np.unique(X_display), np.unique(Y_display),
                    injection_coordinate, args.scale, args.injection_radius,
                    args.injection_zmin, args.injection_zmax,
                )
            else:
                add_injection_region(
                    ax, plane, np.unique(X_display), np.unique(Y_display),
                    np.unique(Z_display), args.scale, args.injection_radius,
                    args.injection_zmin, args.injection_zmax,
                )
        if mesh is not None:
            if quantity == "magnitude":
                colorbar_location = "right" if plane == "xz" else "left"
                fig.colorbar(
                    mesh, ax=ax, orientation="vertical",
                    location=colorbar_location, pad=0.08, aspect=28, label=label,
                )
            else:
                fig.colorbar(
                    mesh, ax=ax, orientation="horizontal", location="bottom",
                    pad=0.14, aspect=45, label=label,
                )
        if plane == "xz":
            if args.xlim is not None:
                ax.set_xlim(args.xlim)
            if args.zlim is not None:
                ax.set_ylim(args.zlim)
            ax.set_aspect("auto")
            ax.set_box_aspect(1.28)
        fig.tight_layout()
        save_figure(fig, output_dir, plane, field_name, quantity)
        plt.close(fig)


def plot_slice_xy(ax, X_RT, Y_RT, Bx, By, Bz, Ex, Ey, Ez, Bmag, Emag, iz, z_cut, unit_label, show_earth, show_magnetic, show_electric, magnetic_quantity, background_field):
    x = X_RT[iz, 0, :]
    y = Y_RT[iz, :, 0]
    bmag = Bmag[iz, :, :]
    bx = Bx[iz, :, :]
    by = By[iz, :, :]
    ex = Ex[iz, :, :]
    ey = Ey[iz, :, :]

    field, cmap, field_label = select_plot_field(bx, by, Bz[iz, :, :], bmag, ex, ey, Ez[iz, :, :], Emag[iz, :, :], background_field, magnetic_quantity)
    mesh = None
    if field is not None:
        mesh = ax.pcolormesh(
            x, y, field, shading="auto", cmap=cmap,
            norm=choose_norm(field, signed=background_field == "B" and magnetic_quantity != "magnitude"),
        )
    if show_earth:
        earth = plt.Circle((0.0, 0.0), 1.0, color="gray", alpha=0.65)
        ax.add_patch(earth)
    ax.set_aspect("equal")
    ax.set_xlabel(rf"$X\ [{unit_label}]$")
    ax.set_ylabel(rf"$Y\ [{unit_label}]$")
    ax.set_title(f"Corte XY (z={z_cut:.2f} {unit_label}) — {visible_fields_label(show_magnetic, show_electric)}")
    ax.grid(True, linestyle=":", alpha=0.45)
    return mesh, field_label


def plot_slice_xz(ax, X_RT, Z_RT, Bx, By, Bz, Ex, Ey, Ez, Bmag, Emag, iy, y_cut, unit_label, show_earth, show_magnetic, show_electric, magnetic_quantity, background_field):
    x = X_RT[0, iy, :]
    z = Z_RT[:, iy, 0]
    bmag = Bmag[:, iy, :]
    bx = Bx[:, iy, :]
    bz = Bz[:, iy, :]
    ex = Ex[:, iy, :]
    ez = Ez[:, iy, :]

    field, cmap, field_label = select_plot_field(bx, By[:, iy, :], bz, bmag, ex, Ey[:, iy, :], ez, Emag[:, iy, :], background_field, magnetic_quantity)
    mesh = None
    if field is not None:
        mesh = ax.pcolormesh(
            x, z, field, shading="auto", cmap=cmap,
            norm=choose_norm(field, signed=magnetic_quantity != "magnitude"),
        )
    if show_earth:
        earth = plt.Circle((0.0, 0.0), 1.0, color="gray", alpha=0.65)
        ax.add_patch(earth)
    # En XZ la caja física es mucho más larga en z que en x. Mantener
    # aspect="equal" comprime el campo en una franja casi ilegible.
    ax.set_aspect("auto")
    ax.margins(x=0.0, y=0.0)
    ax.set_xlabel(rf"$X\ [{unit_label}]$")
    ax.set_ylabel(rf"$Z\ [{unit_label}]$")
    ax.set_title(f"Corte XZ: x horizontal, z vertical (y={y_cut:.2f} {unit_label}) — {visible_fields_label(show_magnetic, show_electric)}")
    ax.grid(True, linestyle=":", alpha=0.45)
    return mesh, field_label


def plot_slice_yz(ax, Y_RT, Z_RT, Bx, By, Bz, Ex, Ey, Ez, Bmag, Emag, ix, x_cut, unit_label, show_earth, show_magnetic, show_electric, magnetic_quantity, background_field):
    y = Y_RT[0, :, ix]
    z = Z_RT[:, 0, ix]
    bmag = Bmag[:, :, ix]
    by = By[:, :, ix]
    bz = Bz[:, :, ix]
    ey = Ey[:, :, ix]
    ez = Ez[:, :, ix]

    field, cmap, field_label = select_plot_field(Bx[:, :, ix], by, bz, bmag, Ex[:, :, ix], ey, ez, Emag[:, :, ix], background_field, magnetic_quantity)
    mesh = None
    if field is not None:
        mesh = ax.pcolormesh(
            y, z, field, shading="auto", cmap=cmap,
            norm=choose_norm(field, signed=background_field == "B" and magnetic_quantity != "magnitude"),
        )
    if show_earth:
        earth = plt.Circle((0.0, 0.0), 1.0, color="gray", alpha=0.65)
        ax.add_patch(earth)
    ax.set_aspect("equal")
    ax.set_xlabel(rf"$Y\ [{unit_label}]$")
    ax.set_ylabel(rf"$Z\ [{unit_label}]$")
    ax.set_title(f"Corte YZ (x={x_cut:.2f} {unit_label}) — {visible_fields_label(show_magnetic, show_electric)}")
    ax.grid(True, linestyle=":", alpha=0.45)
    return mesh, field_label


def plot_3d_quiver(X_RT, Y_RT, Z_RT, Bx, By, Bz, Ex, Ey, Ez, Bmag, Emag, step, show_earth, show_magnetic, show_electric):
    fig = plt.figure(figsize=(13, 7))
    ax = fig.add_subplot(111, projection="3d")

    Xs = X_RT[::step, ::step, ::step]
    Ys = Y_RT[::step, ::step, ::step]
    Zs = Z_RT[::step, ::step, ::step]
    Bxs = Bx[::step, ::step, ::step]
    Bys = By[::step, ::step, ::step]
    Bzs = Bz[::step, ::step, ::step]
    Exs = Ex[::step, ::step, ::step]
    Eys = Ey[::step, ::step, ::step]
    Ezs = Ez[::step, ::step, ::step]
    Bms = Bmag[::step, ::step, ::step]
    Ems = Emag[::step, ::step, ::step]

    if show_magnetic:
        bnorm = np.sqrt(Bxs**2 + Bys**2 + Bzs**2)
        bnorm = np.where(bnorm == 0, 1.0, bnorm)
        U = Bxs / bnorm
        V = Bys / bnorm
        W = Bzs / bnorm
        c_norm_b = choose_norm(Bms)
        colors_b = plt.colormaps["GnBu"](c_norm_b(Bms.ravel()))
        ax.quiver(
            Xs.ravel(), Ys.ravel(), Zs.ravel(),
            U.ravel(), V.ravel(), W.ravel(),
            length=0.65, normalize=False, colors=colors_b, linewidth=0.28, alpha=0.68
        )

    if show_electric:
        enorm = np.sqrt(Exs**2 + Eys**2 + Ezs**2)
        enorm = np.where(enorm == 0, 1.0, enorm)
        Ue = Exs / enorm
        Ve = Eys / enorm
        We = Ezs / enorm
        c_norm_e = choose_norm(Ems)
        colors_e = plt.colormaps["PuBu"](c_norm_e(Ems.ravel()))
        ax.quiver(
            Xs.ravel(), Ys.ravel(), Zs.ravel(),
            Ue.ravel(), Ve.ravel(), We.ravel(),
            length=0.55, normalize=False, colors=colors_e, linewidth=0.24, alpha=0.62
        )

    if show_earth:
        u = np.linspace(0.0, 2.0 * np.pi, 40)
        v = np.linspace(0.0, np.pi, 20)
        xe = np.outer(np.cos(u), np.sin(v))
        ye = np.outer(np.sin(u), np.sin(v))
        ze = np.outer(np.ones_like(u), np.cos(v))
        ax.plot_surface(xe, ye, ze, color="gray", alpha=0.30, linewidth=0)

    ax.set_xlabel(r"$X$")
    ax.set_ylabel(r"$Y$")
    ax.set_zlabel(r"$Z$")
    ax.set_title(f"Campo {visible_fields_label(show_magnetic, show_electric)} 3D")
    ax.set_box_aspect((1, 1, 1))

    if show_magnetic:
        mappable_b = plt.cm.ScalarMappable(norm=c_norm_b, cmap="Oranges")
        mappable_b.set_array([])
        fig.colorbar(
            mappable_b, ax=ax, orientation="horizontal", location="bottom",
            pad=0.12, shrink=0.7, aspect=40, label=r"$|B|\ [T]$",
        )
    if show_electric:
        mappable_e = plt.cm.ScalarMappable(norm=c_norm_e, cmap="Blues")
        mappable_e.set_array([])
        fig.colorbar(
            mappable_e, ax=ax, orientation="horizontal", location="bottom",
            pad=0.24, shrink=0.75, aspect=40, label=r"$|E|\ [T]$",
        )
    fig.tight_layout()


def main():
    parser = argparse.ArgumentParser(description="Visualizador de campos magnetico y electrico GURIS")
    parser.add_argument(
        "--file",
        default=None,
        help="Archivo de campo dentro de fields/ o ruta relativa al proyecto. Si no se indica, usa el primer archivo disponible.",
    )
    parser.add_argument("--list", action="store_true", help="Lista los archivos disponibles en la carpeta fields")
    parser.add_argument("--plane", choices=["xy", "xz", "yz", "3d", "all"], default="xy")
    parser.add_argument("--index", type=int, default=None, help="Indice de corte para la direccion fija")
    parser.add_argument("--coord", type=float, default=None, help="Coordenada del corte en la escala elegida")
    parser.add_argument("--scale", type=float, default=R_T, help="Escala para mostrar coordenadas. Ej: 6.378e6 para R_T, 1e6 para megametros.")
    parser.add_argument("--unit-label", default=r"$R_T$", help="Etiqueta de la unidad en los ejes. Ej: '$Mm$' o '$R_T$'.")
    parser.add_argument(
        "--xlim",
        nargs=2,
        type=float,
        default=None,
        metavar=("XMIN", "XMAX"),
        help="Limites del eje x en las unidades mostradas. Por defecto usa toda la grilla.",
    )
    parser.add_argument(
        "--zlim",
        nargs=2,
        type=float,
        default=None,
        metavar=("ZMIN", "ZMAX"),
        help="Limites del eje z en las unidades mostradas. Por defecto usa toda la grilla.",
    )
    parser.add_argument(
        "--magnetic-quantity",
        choices=["magnitude", "x", "y", "z"],
        default="magnitude",
        help="Fondo magnético: magnitud |B| o componente Bx, By, Bz.",
    )
    parser.add_argument(
        "--electric-quantity",
        choices=["magnitude", "x", "y", "z"],
        default="magnitude",
        help="Fondo eléctrico: magnitud |E| o componente Ex, Ey, Ez.",
    )
    parser.add_argument(
        "--background-field",
        choices=["B", "E", "none"],
        default="B",
        help="Campo del mapa de fondo: B, E o ninguno (por defecto: B).",
    )
    parser.add_argument(
        "--show-injection-region",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Muestra la región cilíndrica de inicialización (por defecto: sí).",
    )
    parser.add_argument("--injection-radius", type=float, default=1.2e6, help="Radio de inyección en metros.")
    parser.add_argument("--injection-zmin", type=float, default=5.049e6, help="Límite z mínimo de inyección en metros.")
    parser.add_argument("--injection-zmax", type=float, default=194.951e6, help="Límite z máximo de inyección en metros.")
    parser.add_argument("--no-earth", action="store_true", help="No dibuja la esfera terrestre de referencia.")
    parser.add_argument("--no-show", action="store_true", help="Sólo guarda las figuras y no abre una ventana interactiva.")
    parser.add_argument("--step3d", type=int, default=3, help="Submuestreo de la grilla para quiver 3D")
    parser.add_argument("--magnetic-field", action=argparse.BooleanOptionalAction, default=True, help="Muestra u oculta el campo magnetico (por defecto: si).")
    parser.add_argument("--electric-field", action=argparse.BooleanOptionalAction, default=True, help="Muestra u oculta el campo electrico (por defecto: si).")
    args = parser.parse_args()

    project_root = Path(__file__).resolve().parent.parent
    fields_dir = project_root / "fields"
    field_files = find_field_files(fields_dir)

    if args.list:
        if not field_files:
            print(f"No se encontraron archivos en {fields_dir}")
        else:
            print("Archivos disponibles en fields:")
            for path in field_files:
                print(f" - {path.relative_to(project_root)}")
        return

    if args.file is None:
        if not field_files:
            raise FileNotFoundError(f"No se encontraron archivos en {fields_dir}. Crea uno primero o usa --file.")
        data_file = field_files[0]
    else:
        data_file = resolve_field_path(args.file)

    if not data_file.exists():
        raise FileNotFoundError(f"Archivo no encontrado: {data_file}")

    output_dir = project_root / "output"
    if args.plane == "xz":
        x_coords, y_coords, z_coords, ncols = scan_field_axes(data_file)
        if args.coord is not None:
            iy = nearest_index(y_coords / args.scale, args.coord)
        else:
            iy = y_coords.size // 2 if args.index is None else np.clip(args.index, 0, y_coords.size - 1)
        slice_arrays = load_xz_slice(
            data_file, iy, y_coords[iy], x_coords, y_coords, z_coords, ncols
        )
        x_slice, y_slice, z_slice, bx_slice, by_slice, bz_slice, ex_slice, ey_slice, ez_slice, bmag_slice, emag_slice = slice_arrays
        arrays = tuple(
            value[:, np.newaxis, :] for value in
            (x_slice, y_slice, z_slice, bx_slice, by_slice, bz_slice,
             ex_slice, ey_slice, ez_slice, bmag_slice, emag_slice)
        )
        X_display, Y_display, Z_display = (
            arrays[0] / args.scale,
            arrays[1] / args.scale,
            arrays[2] / args.scale,
        )
        plot_separate_slice(
            "xz",
            (X_display, Y_display, Z_display, *arrays[3:]),
            0,
            Y_display[0, 0, 0],
            args,
            output_dir,
        )
        return

    data = load_fields(data_file)
    x_raw, y_raw, z_raw, bx_raw, by_raw, bz_raw, ex_raw, ey_raw, ez_raw, bmag_raw, emag_raw = extract_field_components(data)

    x_coords = np.unique(x_raw)
    y_coords = np.unique(y_raw)
    z_coords = np.unique(z_raw)
    Nx, Ny, Nz = len(x_coords), len(y_coords), len(z_coords)

    X = x_raw.reshape((Nz, Ny, Nx))
    Y = y_raw.reshape((Nz, Ny, Nx))
    Z = z_raw.reshape((Nz, Ny, Nx))
    Bx = bx_raw.reshape((Nz, Ny, Nx))
    By = by_raw.reshape((Nz, Ny, Nx))
    Bz = bz_raw.reshape((Nz, Ny, Nx))
    Ex = ex_raw.reshape((Nz, Ny, Nx))
    Ey = ey_raw.reshape((Nz, Ny, Nx))
    Ez = ez_raw.reshape((Nz, Ny, Nx))
    Bmag = bmag_raw.reshape((Nz, Ny, Nx))
    Emag = emag_raw.reshape((Nz, Ny, Nx))

    X_display = X / args.scale
    Y_display = Y / args.scale
    Z_display = Z / args.scale
    if args.plane == "xy":
        if args.coord is not None:
            iz = nearest_index(Z_display[:, 0, 0], args.coord)
        else:
            iz = Nz // 2 if args.index is None else np.clip(args.index, 0, Nz - 1)
        plot_separate_slice(
            "xy",
            (X_display, Y_display, Z_display, Bx, By, Bz, Ex, Ey, Ez, Bmag, Emag),
            iz, Z_display[iz, 0, 0], args, output_dir,
        )

    elif args.plane == "xz":
        if args.coord is not None:
            iy = nearest_index(Y_display[0, :, 0], args.coord)
        else:
            iy = Ny // 2 if args.index is None else np.clip(args.index, 0, Ny - 1)
        plot_separate_slice(
            "xz",
            (X_display, Y_display, Z_display, Bx, By, Bz, Ex, Ey, Ez, Bmag, Emag),
            iy, Y_display[0, iy, 0], args, output_dir,
        )

    elif args.plane == "yz":
        if args.coord is not None:
            ix = nearest_index(X_display[0, 0, :], args.coord)
        else:
            ix = Nx // 2 if args.index is None else np.clip(args.index, 0, Nx - 1)
        plot_separate_slice(
            "yz",
            (X_display, Y_display, Z_display, Bx, By, Bz, Ex, Ey, Ez, Bmag, Emag),
            ix, X_display[0, 0, ix], args, output_dir,
        )

    elif args.plane == "3d":
        step = max(1, args.step3d)
        plot_3d_quiver(X_display, Y_display, Z_display, Bx, By, Bz, Ex, Ey, Ez, Bmag, Emag, step, not args.no_earth, args.magnetic_field, args.electric_field)

    else:
        fig, axes = plt.subplots(1, 3, figsize=(24, 6), constrained_layout=True)
        mesh_xy, label_xy = plot_slice_xy(axes[0], X_display, Y_display, Bx, By, Bz, Ex, Ey, Ez, Bmag, Emag, Nz // 2, Z_display[Nz // 2, 0, 0], args.unit_label, not args.no_earth, args.magnetic_field, args.electric_field, args.magnetic_quantity, args.background_field)
        mesh_xz, label_xz = plot_slice_xz(axes[1], X_display, Z_display, Bx, By, Bz, Ex, Ey, Ez, Bmag, Emag, Ny // 2, Y_display[0, Ny // 2, 0], args.unit_label, not args.no_earth, args.magnetic_field, args.electric_field, args.magnetic_quantity, args.background_field)
        mesh_yz, label_yz = plot_slice_yz(axes[2], Y_display, Z_display, Bx, By, Bz, Ex, Ey, Ez, Bmag, Emag, Nx // 2, X_display[0, 0, Nx // 2], args.unit_label, not args.no_earth, args.magnetic_field, args.electric_field, args.magnetic_quantity, args.background_field)
        if args.show_injection_region:
            add_injection_region(axes[0], "xy", x_coords, y_coords, z_raw[Nz // 2], args.scale, args.injection_radius, args.injection_zmin, args.injection_zmax)
            add_injection_region(axes[1], "xz", x_coords, y_coords, z_coords, args.scale, args.injection_radius, args.injection_zmin, args.injection_zmax)
            add_injection_region(axes[2], "yz", x_coords, y_coords, z_coords, args.scale, args.injection_radius, args.injection_zmin, args.injection_zmax)
        color_mesh = next((mesh for mesh in (mesh_xy, mesh_xz, mesh_yz) if mesh is not None), None)
        color_label = next((label for mesh, label in ((mesh_xy, label_xy), (mesh_xz, label_xz), (mesh_yz, label_yz)) if mesh is not None), None)
        if color_mesh is not None:
            fig.colorbar(
                color_mesh, ax=axes, orientation="horizontal", location="bottom",
                pad=0.12, shrink=0.85, aspect=55, label=color_label,
            )
        plot_3d_quiver(X_display, Y_display, Z_display, Bx, By, Bz, Ex, Ey, Ez, Bmag, Emag, max(1, args.step3d), not args.no_earth, args.magnetic_field, args.electric_field)

    if not args.no_show:
        plt.show()


if __name__ == "__main__":
    main()
