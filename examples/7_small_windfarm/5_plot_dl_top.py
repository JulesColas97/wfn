"""Farm SPL: source x deltaL for each turbine, then energetic sum over the turbines.

Uses ``results/nrel_<i>.nc`` (0_run_source.py) and ``results/deltaL_<i>.nc`` (2_read_wape.py).
"""
import matplotlib.pyplot as plt
import xarray as xr

from wfn import spl, units
from wfn.propagation import DeltaL, PropagationConfig

FREQ = 800
h = 40
kw = dict(x="x", y="y")
cfg = PropagationConfig.from_yaml("input.yaml")

DL, free, prop = [], [], []
for i in range(len(cfg.source_positions())):
    src = xr.open_dataset(f"results/nrel_{i}.nc")
    dl = DeltaL.load(cfg.output_file(i))
    DL.append(dl)
    
    

fig,axes = plt.subplots(1,2,figsize=(10,4),sharey=True)
DL[0].sel(z=2,freq=FREQ,source_height=h).deltaL.plot(ax=axes[0],cmap="RdBu_r",vmin=-10,vmax=10, **kw)
axes[0].set_aspect("equal")
DL[1].sel(z=2,freq=FREQ,source_height=h).deltaL.plot(ax=axes[1],cmap="RdBu_r",vmin=-10,vmax=10, **kw)
axes[1].set_aspect("equal")
plt.show()
