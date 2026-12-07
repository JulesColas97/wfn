"""Once the Slurm jobs are done: deltaL of each turbine on the receiver grid.

The angles of every case folder were split in several runs, but WAPE writes one file per
angle (``c0_<tau>.h5``), so they are read as if they came from one run.
Each turbine is saved as ``results/deltaL_<i>.nc``.
"""
from wfn.propagation import DeltaL, PropagationConfig

cfg = PropagationConfig.from_yaml("input.yaml")
for i in range(len(cfg.source_positions())):
    dl = DeltaL.from_yaml("input.yaml", isource=i)
    dl = dl.refine_angle().loop_angle()      # 10 deg -> 5 deg, then close the circle
    dl = dl.to_grid()                        # receiver grid of input.yaml
    print("saved", dl.save(cfg.output_file(i)))
