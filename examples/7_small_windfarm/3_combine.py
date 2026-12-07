"""Farm SPL: source x deltaL for each turbine, then energetic sum over the turbines.

Uses ``results/nrel_<i>.nc`` (0_run_source.py) and ``results/deltaL_<i>.nc`` (2_read_wape.py).
"""
import matplotlib.pyplot as plt
import xarray as xr

from wfn import spl, units
from wfn.propagation import DeltaL, PropagationConfig

FREQ = 800
kw = dict(x="x", y="y")
cfg = PropagationConfig.from_yaml("input.yaml")

DL, free, prop = [], [], []
for i in range(len(cfg.source_positions())):
    src = xr.open_dataset(f"results/nrel_{i}.nc")
    dl = DeltaL.load(cfg.output_file(i))
    DL.append(dl)
    
    # # dl.attrs.update(field="deltaL", converted_from_TL=1)
    # # dl.save(cfg.output_file(i))
    # # continue
    # dl.sel(z=2,freq=FREQ,source_height=90).deltaL.plot(cmap="RdBu_r",vmin=-10,vmax=10)
    # plt.gca().set_aspect("equal")
    # plt.show()
    
    out = spl.combine(src,dl)
    
    # rotor total, energetic average over the rotation
    free.append(units.db_mean(units.db_sum(units.spl(src), ("blade", "seg")), "beta"))
    prop.append(units.db_mean(units.db_sum(units.spl(out), ("blade", "seg")), "beta"))

fig,axes = plt.subplots(1,2,figsize=(10,4),sharey=True)
DL[0].sel(z=2,freq=FREQ,source_height=90).deltaL.plot(ax=axes[0],cmap="RdBu_r",vmin=-10,vmax=10, **kw)
axes[0].set_aspect("equal")
DL[1].sel(z=2,freq=FREQ,source_height=90).deltaL.plot(ax=axes[1],cmap="RdBu_r",vmin=-10,vmax=10, **kw)
axes[1].set_aspect("equal")

fig,axes = plt.subplots(1,2,figsize=(10,4),sharey=True)
prop[0].sel(z=2,freq=FREQ).plot(ax=axes[0],cmap="RdBu_r",vmin=0,vmax=50, **kw)
axes[0].set_aspect("equal")
prop[1].sel(z=2,freq=FREQ).plot(ax=axes[1],cmap="RdBu_r",vmin=0,vmax=50, **kw)
axes[1].set_aspect("equal")

free = units.db_sum(xr.concat(free, "turbine"), "turbine")
prop = units.db_sum(xr.concat(prop, "turbine"), "turbine")
xr.Dataset({"spl_free": free, "spl": prop}).to_netcdf("results/spl_farm.nc")

fig, axes = plt.subplots(1, 3, figsize=(16, 4), sharey=True)
free.isel(z=0).sel(freq=FREQ).plot(ax=axes[0], cmap="viridis", 
                                   vmin=0,vmax=40,cbar_kwargs={"label": "SPL (dB/Hz)"},**kw)
prop.isel(z=0).sel(freq=FREQ).plot(ax=axes[1], cmap="viridis",
                                   vmin=0,vmax=40,cbar_kwargs={"label": "SPL (dB/Hz)"},**kw)

(prop - free).isel(z=0).sel(freq=FREQ).plot(ax=axes[2], cmap="RdBu_r", vmin=-15, vmax=15, **kw)
for ax, title in zip(axes, ["free field SPL", "SPL with propagation", "difference"]):
    ax.plot([p[0] for p in cfg.source_positions()], [p[1] for p in cfg.source_positions()], "k^")
    ax.set_aspect("equal")
    ax.set_title(f"{title}, f = {FREQ} Hz")
plt.tight_layout()
plt.savefig("spl_farm.png", dpi=150)
print("saved results/spl_farm.nc and spl_farm.png")
plt.show()
