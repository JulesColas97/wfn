import h5py
import numpy as np
import matplotlib.pyplot as plt


with h5py.File("data/flow.h5", "r") as f:
    x = np.array(f["x"])      # replace with the real names from step 1
    y = np.array(f["y"])
    z = np.array(f["z"])
    u = np.array(f["u"])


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
