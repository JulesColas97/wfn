"""Write the WAPE runs of the two turbines and the Slurm script (launcher ``slurm_mare``).

Run on MareNostrum 5 (with the WAPE executable compiled there), then::

    cd results/wape && sbatch run.sh      # one job, one task per line of sims.txt

Folders: ``results/wape/t<i>/<int(height)>/input_t<j>.nml`` (one namelist per chunk of angles).
To run on this machine instead, set ``launcher: {type: local, ncore: 8}`` and call ``run_cases(cfg)``.
"""
from wfn.propagation import PropagationConfig, prepare_cases, tau_chunks

cfg = PropagationConfig.from_yaml("input.yaml")
dirs = prepare_cases(cfg)

n_chunks = len(tau_chunks(cfg))
print(f"{len(dirs)} cases x {n_chunks} tau chunks = {len(dirs) * n_chunks} tasks in one job")
print(f"submit with: cd {cfg.work_path} && sbatch run.sh")
