import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# --- 1. Cargar los datos ---
data_file = Path(__file__).resolve().parent.parent / "output" / "gc_txt_fields.dat"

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

data = data.reshape((-1, ncols))

# Extraer columnas
x_raw = data[:, 0]
y_raw = data[:, 1]
z_raw = data[:, 2]
bx_raw = data[:, 3]
by_raw = data[:, 4]
bz_raw = data[:, 5]
bmag_raw = data[:, 6]
ex_raw = data[:, 7]
ey_raw = data[:, 8]
ez_raw = data[:, 9]
emag_raw = data[:, 10]

# --- 2. Reconstruir la grilla bidimensional ---
# numpy.loadtxt lee de forma plana, necesitamos reorganizar en matrices 2D (Nx, Nz)
# Identificamos las coordenadas únicas para reconstruir la malla
x_coords = np.unique(x_raw)
y_coords = np.unique(y_raw)
z_coords = np.unique(z_raw)
Nx, Ny, Nz = len(x_coords), len(y_coords), len(z_coords)

X = x_raw.reshape((Nz, Nx))
Y = y_raw.reshape((Nz, Nx))
Z = z_raw.reshape((Nz, Nx))
Bx = bx_raw.reshape((Nz, Nx))
By = by_raw.reshape((Nz, Nx))
Bz = bz_raw.reshape((Nz, Nx))
Bmag = bmag_raw.reshape((Nz, Nx))

# Escalar a Radios Terrestres (R_T) para una mejor lectura visual
R_T = 6.378e6
X_RT = X / R_T
Y_RT = Y / R_T
Z_RT = Z / R_T

