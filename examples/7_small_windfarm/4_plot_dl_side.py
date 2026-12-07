from wfn.propagation import PeResults
import matplotlib.pyplot as plt 

tau = 0
h = 40
turbine_index = 0
freq = 100
fname = f"../../../mare/simu/test/farm/wape/t{turbine_index}/{h}/c0_{tau:04d}.h5"

pe = PeResults.from_file(fname,side=True)

fig, axes = plt.subplots(2,1,sharex=True)
pe.u.plot(ax=axes[0],cmap="viridis",x="r",y="z",vmin=0,vmax=30)
plt.gca().set_aspect("equal")
pe.deltaL.sel(freq=freq,method="nearest").plot(ax=axes[1],cmap="RdBu_r",x="r",y="z",vmin=-12,vmax=12)
plt.gca().set_aspect("equal")
plt.show()
