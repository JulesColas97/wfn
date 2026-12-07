"""3D flow of a wind farm: power-law inflow + Gaussian wakes (Bastankhah & Porte-Agel 2014).

Wind along +x. Writes x, y, z (1D) and u, v, w (shape (nx, ny, nz)) in an h5 file
readable by WAPE (external_flow: true, fname_flow: <file>).
"""
import h5py
import matplotlib.pyplot as plt
import numpy as np

# ---------------------------------------------------------------- inputs
x = np.arange(-1000, 1630 + 1, 10.0)      # grid [m]
y = np.arange(-1000, 1000 + 1, 10.0)
z = np.arange(0, 300 + 1, 5.0)

u_ref = 15.0                              # inflow: u = u_ref (z / z_ref)^alpha
z_ref = 90.0
alpha = 0.6

# turbines: x, y, hub height, rotor diameter, thrust coefficient
turbines = [
    dict(x=0.0,   y=0.0, hub=90.0, D=126.0, Ct=0.8),
    dict(x=630.0, y=0.0, hub=90.0, D=126.0, Ct=0.8),
]
k_wake = 0.04                             # wake growth rate (~ 0.38 TI + 0.004)

output = "flow.h5"


# ---------------------------------------------------------------- model
def inflow(z):
    """Power-law profile, 0 at and below the ground."""
    return np.where(z > 0, u_ref * (np.maximum(z, 1e-6) / z_ref) ** alpha, 0.0)


def wake_deficit(X, Y, Z, t):
    """Relative velocity deficit (Delta u / u_inf) of one turbine, 0 upstream."""
    D, Ct = t["D"], t["Ct"]
    dx = X - t["x"]
    beta = 0.5 * (1 + np.sqrt(1 - Ct)) / np.sqrt(1 - Ct)
    sigma = D * (k_wake * np.maximum(dx, 0) / D + 0.2 * np.sqrt(beta))      # wake width
    C = 1 - np.sqrt(np.clip(1 - Ct / (8 * (sigma / D) ** 2), 0, 1))        # centreline deficit
    r2 = (Y - t["y"]) ** 2 + (Z - t["hub"]) ** 2
    return np.where(dx > 0, C * np.exp(-r2 / (2 * sigma**2)), 0.0)


X, Y, Z = np.meshgrid(x, y, z, indexing="ij")          # shape (nx, ny, nz)
deficit2 = sum(wake_deficit(X, Y, Z, t) ** 2 for t in turbines)   # sum of squares
u = inflow(Z) * (1 - np.sqrt(deficit2))
v = np.zeros_like(u)
w = np.zeros_like(u)

iy = np.argmin(np.abs(y - 0.0))
iz = np.argmin(np.abs(z - 90.0))


fig, (ax1, ax2) = plt.subplots(nrows=2, sharex=True)
ax1.pcolormesh(x,z, u[:,iy,:].T)
ax1.set_aspect("equal")
ax1.set_ylabel("z (m)")

ax2.pcolormesh(x,y, u[:,:,iz].T)
ax2.set_aspect("equal")
ax2.set_xlabel("x (m)")
ax2.set_ylabel("y (m)")
ax2.sharex(ax1)
# plt.tight_layout()
plt.show()

# ---------------------------------------------------------------- output
# with h5py.File(output, "w") as f:
#     f["x"], f["y"], f["z"] = x, y, z
#     f["u"], f["v"], f["w"] = u, v, w
#     f.attrs.update(u_ref=u_ref, z_ref=z_ref, alpha=alpha, k_wake=k_wake,
#                    turbines=np.array([[t["x"], t["y"], t["hub"], t["D"], t["Ct"]] for t in turbines]))
# print(f"saved {output}: u {u.shape}, min {u.min():.2f}, max {u.max():.2f} m/s")
