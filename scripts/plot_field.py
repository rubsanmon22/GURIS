import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import argparse
from pathlib import Path

R_T = 6.378e6


def load_fields(data_file: Path):
    # Algunas salidas Fortran parten numeros cientificos entre lineas (p. ej. "E-\n26").
    # Reparamos ese formato antes de convertir a matriz numerica.
    raw_text = data_file.read_text()
    clean_text = []
    for line in raw_text.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        clean_text.append(stripped)

    joined = "\n".join(clean_text)
    joined = joined.replace("E-\n", "E-").replace("E+\n", "E+")

    data = np.fromstring(joined, sep=" ")
    ncols = 11  # x y z Bx By Bz |B| Ex Ey Ez |E|
    if data.size % ncols != 0:
        raise ValueError(
            f"Formato inesperado en {data_file}: se esperaban multiplos de {ncols} columnas, "
            f"pero se leyeron {data.size} valores."
        )

    return data.reshape((-1, ncols))


def choose_norm(values):
    positive = values[values > 0]
    if positive.size > 0:
        return mcolors.LogNorm(vmin=positive.min(), vmax=values.max())
    return mcolors.Normalize(vmin=values.min(), vmax=values.max())


def nearest_index(coords, target):
    return int(np.argmin(np.abs(coords - target)))


def plot_slice_xy(ax, X_RT, Y_RT, Bx, By, Bmag, iz, z_cut):
    x = X_RT[iz, 0, :]
    y = Y_RT[iz, :, 0]
    bmag = Bmag[iz, :, :]
    bx = Bx[iz, :, :]
    by = By[iz, :, :]

    mesh = ax.pcolormesh(x, y, bmag, shading="auto", cmap="viridis", norm=choose_norm(bmag))
    ax.streamplot(x, y, bx, by, color="white", density=1.4, linewidth=0.9, arrowsize=1.0)
    earth = plt.Circle((0.0, 0.0), 1.0, color="gray", alpha=0.65)
    ax.add_patch(earth)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$X\ [R_T]$")
    ax.set_ylabel(r"$Y\ [R_T]$")
    ax.set_title(f"Corte XY (z={z_cut:.2f} $R_T$)")
    ax.grid(True, linestyle=":", alpha=0.45)
    return mesh


def plot_slice_xz(ax, X_RT, Z_RT, Bx, Bz, Bmag, iy, y_cut):
    x = X_RT[0, iy, :]
    z = Z_RT[:, iy, 0]
    bmag = Bmag[:, iy, :]
    bx = Bx[:, iy, :]
    bz = Bz[:, iy, :]

    mesh = ax.pcolormesh(x, z, bmag, shading="auto", cmap="viridis", norm=choose_norm(bmag))
    ax.streamplot(x, z, bx, bz, color="white", density=1.4, linewidth=0.9, arrowsize=1.0)
    earth = plt.Circle((0.0, 0.0), 1.0, color="gray", alpha=0.65)
    ax.add_patch(earth)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$X\ [R_T]$")
    ax.set_ylabel(r"$Z\ [R_T]$")
    ax.set_title(f"Corte XZ (y={y_cut:.2f} $R_T$)")
    ax.grid(True, linestyle=":", alpha=0.45)
    return mesh


def plot_slice_yz(ax, Y_RT, Z_RT, By, Bz, Bmag, ix, x_cut):
    y = Y_RT[0, :, ix]
    z = Z_RT[:, 0, ix]
    bmag = Bmag[:, :, ix]
    by = By[:, :, ix]
    bz = Bz[:, :, ix]

    mesh = ax.pcolormesh(y, z, bmag, shading="auto", cmap="viridis", norm=choose_norm(bmag))
    ax.streamplot(y, z, by, bz, color="white", density=1.4, linewidth=0.9, arrowsize=1.0)
    earth = plt.Circle((0.0, 0.0), 1.0, color="gray", alpha=0.65)
    ax.add_patch(earth)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$Y\ [R_T]$")
    ax.set_ylabel(r"$Z\ [R_T]$")
    ax.set_title(f"Corte YZ (x={x_cut:.2f} $R_T$)")
    ax.grid(True, linestyle=":", alpha=0.45)
    return mesh


def plot_3d_quiver(X_RT, Y_RT, Z_RT, Bx, By, Bz, Bmag, step):
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection="3d")

    Xs = X_RT[::step, ::step, ::step]
    Ys = Y_RT[::step, ::step, ::step]
    Zs = Z_RT[::step, ::step, ::step]
    Bxs = Bx[::step, ::step, ::step]
    Bys = By[::step, ::step, ::step]
    Bzs = Bz[::step, ::step, ::step]
    Bms = Bmag[::step, ::step, ::step]

    # Normalizar vectores para mostrar direccion y usar color para intensidad.
    norm = np.sqrt(Bxs**2 + Bys**2 + Bzs**2)
    norm = np.where(norm == 0, 1.0, norm)
    U = Bxs / norm
    V = Bys / norm
    W = Bzs / norm

    c_norm = choose_norm(Bms)
    colors = plt.cm.plasma(c_norm(Bms.ravel()))
    ax.quiver(
        Xs.ravel(), Ys.ravel(), Zs.ravel(),
        U.ravel(), V.ravel(), W.ravel(),
        length=0.65, normalize=False, colors=colors, linewidth=0.4
    )

    # Esfera de referencia para la Tierra (R=1 en unidades RT).
    u = np.linspace(0.0, 2.0 * np.pi, 40)
    v = np.linspace(0.0, np.pi, 20)
    xe = np.outer(np.cos(u), np.sin(v))
    ye = np.outer(np.sin(u), np.sin(v))
    ze = np.outer(np.ones_like(u), np.cos(v))
    ax.plot_surface(xe, ye, ze, color="gray", alpha=0.30, linewidth=0)

    ax.set_xlabel(r"$X\ [R_T]$")
    ax.set_ylabel(r"$Y\ [R_T]$")
    ax.set_zlabel(r"$Z\ [R_T]$")
    ax.set_title("Campo magnetico 3D (direccion + intensidad)")
    ax.set_box_aspect((1, 1, 1))

    mappable = plt.cm.ScalarMappable(norm=c_norm, cmap="plasma")
    mappable.set_array([])
    fig.colorbar(mappable, ax=ax, pad=0.08, shrink=0.7, label=r"$|B|\ [T]$")
    plt.tight_layout()


def main():
    parser = argparse.ArgumentParser(description="Visualizador de campo magnetico GURIS")
    parser.add_argument("--file", default="output/gc_txt_fields.dat", help="Archivo de campo")
    parser.add_argument("--plane", choices=["xy", "xz", "yz", "3d", "all"], default="xz")
    parser.add_argument("--index", type=int, default=None, help="Indice de corte para la direccion fija")
    parser.add_argument("--coord", type=float, default=None, help="Coordenada del corte en R_T")
    parser.add_argument("--step3d", type=int, default=3, help="Submuestreo de la grilla para quiver 3D")
    args = parser.parse_args()

    data_file = Path(__file__).resolve().parent.parent / args.file
    data = load_fields(data_file)

    x_raw = data[:, 0]
    y_raw = data[:, 1]
    z_raw = data[:, 2]
    bx_raw = data[:, 3]
    by_raw = data[:, 4]
    bz_raw = data[:, 5]
    bmag_raw = data[:, 6]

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
    Bmag = bmag_raw.reshape((Nz, Ny, Nx))

    X_RT = X / R_T
    Y_RT = Y / R_T
    Z_RT = Z / R_T

    if args.plane == "xy":
        if args.coord is not None:
            iz = nearest_index(Z_RT[:, 0, 0], args.coord)
        else:
            iz = Nz // 2 if args.index is None else np.clip(args.index, 0, Nz - 1)
        fig, ax = plt.subplots(figsize=(8, 7))
        mesh = plot_slice_xy(ax, X_RT, Y_RT, Bx, By, Bmag, iz, Z_RT[iz, 0, 0])
        fig.colorbar(mesh, ax=ax, label=r"$|B|\ [T]$")

    elif args.plane == "xz":
        if args.coord is not None:
            iy = nearest_index(Y_RT[0, :, 0], args.coord)
        else:
            iy = Ny // 2 if args.index is None else np.clip(args.index, 0, Ny - 1)
        fig, ax = plt.subplots(figsize=(8, 7))
        mesh = plot_slice_xz(ax, X_RT, Z_RT, Bx, Bz, Bmag, iy, Y_RT[0, iy, 0])
        fig.colorbar(mesh, ax=ax, label=r"$|B|\ [T]$")

    elif args.plane == "yz":
        if args.coord is not None:
            ix = nearest_index(X_RT[0, 0, :], args.coord)
        else:
            ix = Nx // 2 if args.index is None else np.clip(args.index, 0, Nx - 1)
        fig, ax = plt.subplots(figsize=(8, 7))
        mesh = plot_slice_yz(ax, Y_RT, Z_RT, By, Bz, Bmag, ix, X_RT[0, 0, ix])
        fig.colorbar(mesh, ax=ax, label=r"$|B|\ [T]$")

    elif args.plane == "3d":
        step = max(1, args.step3d)
        plot_3d_quiver(X_RT, Y_RT, Z_RT, Bx, By, Bz, Bmag, step)

    else:  # all
        fig, axes = plt.subplots(1, 3, figsize=(18, 6))
        mesh_xy = plot_slice_xy(axes[0], X_RT, Y_RT, Bx, By, Bmag, Nz // 2, Z_RT[Nz // 2, 0, 0])
        mesh_xz = plot_slice_xz(axes[1], X_RT, Z_RT, Bx, Bz, Bmag, Ny // 2, Y_RT[0, Ny // 2, 0])
        mesh_yz = plot_slice_yz(axes[2], Y_RT, Z_RT, By, Bz, Bmag, Nx // 2, X_RT[0, 0, Nx // 2])
        fig.colorbar(mesh_yz, ax=axes, label=r"$|B|\ [T]$", shrink=0.85)
        _ = (mesh_xy, mesh_xz)
        plt.tight_layout()
        plot_3d_quiver(X_RT, Y_RT, Z_RT, Bx, By, Bz, Bmag, max(1, args.step3d))

    plt.show()


if __name__ == "__main__":
    main()


