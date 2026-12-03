"""Run the WAPE cases: on this machine (``local``) or on MareNostrum 5 with Slurm (``slurm_mare``).

The ``launcher`` subsection of ``propagation`` picks the class by its ``type``::

    launcher:
      type: slurm_mare      # default: local
      ncore: 72             # local: runs at the same time; slurm: total number of tasks of the job
      account: upm101
      qos: gp_resa
      job_name: ewape
      time: "02:00:00"
      # tau_split: 4        # optional, else ``ncore // n_cases`` (clipped to [1, n_tau])

A run is one namelist file. When the angles are split (``tau_split > 1``), each case folder holds
``input_t0.nml, input_t1.nml, ...`` run with ``./2D_WAPE -f input_t<j>.nml``. WAPE writes one file per
angle, so the runs of one folder do not overwrite each other.
"""
from __future__ import annotations

import dataclasses
import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from typing import ClassVar, Optional

import numpy as np

from ..config import converter, structure

EXE_NAME = "2D_WAPE"  # name of the executable in every case folder (both backends)


def _command(nml: Path | str) -> tuple[str, str]:
    """Arguments of the executable and log file stem of the namelist ``nml``."""
    stem = Path(nml).stem
    if stem == "input":  # default input file of the Fortran codes
        return "", "out"
    return f" -f {Path(nml).name}", f"out_{stem}"


def write_run_script(runs: list[Path], work_dir: str | Path) -> Path:
    """Write ``<work_dir>/run.sh`` that runs ``2D_WAPE`` for every namelist file of ``runs``.

    ``runs`` may also be case folders (then ``input.nml`` is used).
    """
    work_dir = Path(work_dir)
    lines = ["#!/bin/bash"]
    for run in runs:
        run = Path(run)
        nml = run if run.suffix == ".nml" else run / "input.nml"
        args, log = _command(nml)
        rel = os.path.relpath(nml.parent, work_dir)
        lines += [f"cd {rel}/", f"time ./{EXE_NAME}{args} >{log}.out", "cd - >/dev/null"]
    script = work_dir / "run.sh"
    script.write_text("\n".join(lines) + "\n")
    script.chmod(0o755)
    return script


def find_runs(work_dir: str | Path) -> list[Path]:
    """Namelist files of every case of ``work_dir`` (any folder depth)."""
    return sorted(p for p in Path(work_dir).rglob("input*.nml") if any(p.parent.glob("2D_*WAPE")))


def _run_case(nml: Path) -> float:
    """Run the WAPE executable on one namelist file, return the run time [s]."""
    case_dir = nml.parent
    exe = next(case_dir.glob("2D_*WAPE"))  # 2D_WAPE (or 2D_EWAPE in old folders)
    cmd = [f"./{exe.name}"] if nml.stem == "input" else [f"./{exe.name}", "-f", nml.name]
    log = "" if nml.stem == "input" else f"_{nml.stem}"
    t0 = time.perf_counter()
    with open(case_dir / f"out{log}.out", "w") as out, open(case_dir / f"err{log}.err", "w") as err:
        subprocess.run(cmd, cwd=case_dir, stdout=out, stderr=err, check=True)
    return time.perf_counter() - t0


def run_local(work_dir: str | Path, n_jobs: int = 1, verbose: bool = True) -> None:
    """Run every case of ``work_dir``, ``n_jobs`` at the same time.

    With ``verbose``, prints a line each time a run is finished: ``[3/12] t0/90/input_t1.nml done in 41.2 s``.
    The output of each run is in ``out[_<nml>].out`` and ``err[_<nml>].err`` of its folder.
    """
    work_dir = Path(work_dir)
    runs = find_runs(work_dir)
    n = len(runs)
    t_start = time.perf_counter()
    with ThreadPoolExecutor(n_jobs) as pool:
        futures = {pool.submit(_run_case, r): r for r in runs}
        for i, fut in enumerate(as_completed(futures), start=1):
            nml = futures[fut]
            rel = os.path.relpath(nml, work_dir)
            try:
                dt = fut.result()
            except subprocess.CalledProcessError as e:
                raise RuntimeError(f"WAPE run {rel} failed (exit {e.returncode}), see the err*.err files of {nml.parent}") from e
            if verbose:
                total = time.perf_counter() - t_start
                print(f"[{i}/{n}] {rel} done in {dt:.1f} s (total {total:.1f} s)", flush=True)


# ------------------------------------------------------------------ launcher configs
@dataclass
class LauncherConfig:
    """``launcher`` subsection of ``propagation``. Use :meth:`from_dict` to get the class of ``type``."""

    type: ClassVar[str] = ""
    _registry: ClassVar[dict] = {}  # type name -> class (``type`` is shadowed here)

    ncore: int = 1
    tau_split: Optional[int] = None  # number of tau chunks per case, None: ``ncore // n_cases``

    def __init_subclass__(cls, type_name: str | None = None, **kwargs):
        super().__init_subclass__(**kwargs)
        if type_name is not None:
            cls.type = type_name
            LauncherConfig._registry[type_name] = cls

    @classmethod
    def from_dict(cls, data: dict | None) -> "LauncherConfig":
        """Launcher of ``data["type"]`` (default ``local``), unknown keys raise."""
        data = dict(data or {})
        name = data.pop("type", "local")
        if name not in cls._registry:
            raise ValueError(f"unknown launcher type {name!r}, expected one of {tuple(cls._registry)}")
        return structure(data, cls._registry[name])

    def n_tau_split(self, n_cases: int, n_tau: int) -> int:
        """Number of tau chunks per case: enough to use the ``ncore`` cores, at most ``n_tau``."""
        n = self.tau_split if self.tau_split else self.ncore // max(n_cases, 1)
        return int(np.clip(n, 1, n_tau))

    def write(self, runs: list[Path], work_dir: Path) -> Path:
        """Write the script(s) that run the namelist files ``runs``, return the script to call."""
        raise NotImplementedError

    def run(self, work_dir: Path) -> None:
        """Run (or submit) the cases written in ``work_dir``."""
        raise NotImplementedError


# saved configs (e.g. ``DeltaL.save``) keep the launcher type and the fields of its subclass
converter.register_unstructure_hook_func(
    lambda t: isinstance(t, type) and issubclass(t, LauncherConfig),
    lambda obj: {"type": obj.type, **dataclasses.asdict(obj)},
)


@dataclass
class LocalLauncher(LauncherConfig, type_name="local"):
    """Run the cases on this machine, ``ncore`` at the same time (``run.sh`` runs them one by one)."""

    def write(self, runs, work_dir):
        return write_run_script(runs, work_dir)

    def run(self, work_dir):
        run_local(work_dir, n_jobs=self.ncore)


SLURM_TEMPLATE = """#!/bin/bash
#SBATCH --account={account}
#SBATCH --qos={qos}
#SBATCH --job-name={job_name}
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --ntasks={ntask}
#SBATCH --cpus-per-task=1
#SBATCH --time={time}

module purge
module load {modules}

# Stability variables
export KMP_AFFINITY=granularity=fine,compact,1,0
export KMP_STACKSIZE=1g
export MKL_CBWR=COMPATIBLE
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_SERIAL=YES
ulimit -s unlimited

# one line per run: <case folder>/<namelist file>
mapfile -t SIMS < {sim_file}

for SIM in "${{SIMS[@]}}"; do
    (
        DIR=$(dirname "$SIM")
        INP=$(basename "$SIM" .nml)
        cd "$DIR" || exit
        srun --ntasks=1 --cpus-per-task=1 --exact ./{exe} -f "$INP.nml" > "out_$INP.out" 2> "err_$INP.err"
    ) &
done
wait
"""


@dataclass
class SlurmMareLauncher(LauncherConfig, type_name="slurm_mare"):
    """One Slurm job on MareNostrum 5 that runs every namelist at the same time (old ``distribute`` scripts).

    ``ncore`` is the total number of tasks: the angles are split so that ``n_cases x tau_split <= ncore``.
    Writes in ``work_dir``: ``sims.txt`` (one namelist per line) and ``run.sh`` with ``--ntasks = len(sims)``.
    Each run is started with ``srun --ntasks=1 --exact``, so the job can span several nodes.
    """

    ncore: int = 96
    account: str = ""
    qos: str = "gp_resa"
    job_name: str = "wape"
    time: str = "02:00:00"
    modules: list[str] = field(default_factory=lambda: ["intel", "mkl", "impi", "hdf5"])

    def write(self, runs, work_dir):
        work_dir = Path(work_dir)
        (work_dir / "logs").mkdir(exist_ok=True)
        (work_dir / "sims.txt").write_text("\n".join(os.path.relpath(r, work_dir) for r in runs) + "\n")
        script = work_dir / "run.sh"
        script.write_text(SLURM_TEMPLATE.format(
            account=self.account, qos=self.qos, job_name=self.job_name, ntask=len(runs),
            time=self.time, modules=" ".join(self.modules), sim_file="sims.txt", exe=EXE_NAME))
        script.chmod(0o755)
        return script

    def run(self, work_dir):
        subprocess.run(["sbatch", "run.sh"], cwd=work_dir, check=True)
