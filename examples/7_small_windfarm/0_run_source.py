"""Free-field source of the two NREL 5MW turbines of input.yaml on the receiver grid.

Each turbine is saved as ``results/nrel_<i>.nc``. Can run locally (no WAPE needed).
"""
from wfn.receivers import ReceiversConfig
from wfn.source import WindTurbineNoise

src = WindTurbineNoise.from_yaml("input.yaml")
src.compute_all(ReceiversConfig.from_yaml("input.yaml"))
print("saved", [f"{src.output}_{i}.nc" for i in range(len(src.hub_positions))])
