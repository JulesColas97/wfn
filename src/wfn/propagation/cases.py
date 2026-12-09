"""Prepare one WAPE run folder per (source position, sweep values, source height).

Folder layout (without ``sweep``, same as the old code)::

    <work_dir>/t<isource>/<int(height)>/input.nml
    <work_dir>/t<isource>/<int(height)>/2D_WAPE
    <work_dir>/t<isource>/<int(height)>/<case_name>_<tau>.h5   (written by WAPE)

With ``sweep: {phi_wave: [0, 1.57], A_wave: [1, 2]}`` one level per key is added::

    <work_dir>/t<isource>/phi_wave_<v>/A_wave_<v>/<int(height)>/input.nml

With a launcher that splits the angles (``launcher.tau_split``, or automatic from ``launcher.ncore``),
the folders are the same but hold one namelist per chunk of angles::

    <work_dir>/t<isource>/<int(height)>/input_t0.nml, input_t1.nml, ...

WAPE writes one ``<case_name>_<tau>.h5`` per angle, so the results are read the same way.

In every run the source is at the origin of the WAPE domain.
"""
from __future__ import annotations

import dataclasses
import logging
import shutil
from pathlib import Path
import os

import numpy as np

from .config import FILE_KEYS, PropagationConfig, WapeInputs, sweep_label
from .launcher import EXE_NAME
from .namelist import write_namelist

logger = logging.getLogger(__name__)

def case_dir(cfg: PropagationConfig, isource: int, height: float, params: dict | None = None) -> Path:
    """Run folder of one (source, sweep values ``params``, height) case."""
    path = cfg.work_path / f"t{isource}"
    for key, value in (params or {}).items():
        path = path / f"{key}_{sweep_label(key, value)}"
    return path / f"{int(height)}"



def file_inputs(cfg: PropagationConfig, isource: int, height: float, params: dict | None = None) -> dict:
    """File paths of ``wape`` given relative to the input file, rewritten relative to the case folder.

    A file key in ``sweep`` (e.g. ``fname_wave``, one run per wave file) takes its value from ``params``.
    """
    folder = case_dir(cfg, isource, height, params)
    out = {}
    for key in FILE_KEYS:
        value = (params or {}).get(key, getattr(cfg.wape, key, None))
        if value is None:
            continue
        path = cfg.path(value)          # relative to input.yaml (absolute paths stay as they are)
        out[key] = os.path.relpath(path, folder)
    return out



def local_domain(cfg: PropagationConfig, isource: int) -> dict:
    """WAPE domain extents around source ``isource`` (empty dict if no ``domain`` is set)."""
    if cfg.domain is None:
        return {}
    d = cfg.domain
    xs, ys = cfg.source_positions()[isource][:2]
    return dict(
        Lx1=d.xmax - xs,
        Lx2=xs - d.xmin,
        Ly1=d.ymax - ys,
        Ly2=ys - d.ymin,
        Lz=d.zmax,
        Xs_flow=xs,
        Ys_flow=ys,
        **cfg.wape.local_domain_extra(xs, ys),
    )


def case_inputs(cfg: PropagationConfig, isource: int, height: float, params: dict | None = None,
                tau: list[float] | None = None) -> WapeInputs:
    """Namelist parameters of one case (``params``: values of the ``sweep`` keys, ``tau``: angles of
    this run, default all ``cfg.angles()``).

    The resolved angles are written as an explicit ``tau`` list and ``taumin/taumax/nb_tau`` are
    cleared: the Fortran codes give priority to them, and would otherwise ignore the list.
    """
    files = file_inputs(cfg, isource, height, params)      # swept file keys included
    return dataclasses.replace(
        cfg.wape,
        **{k: v for k, v in (params or {}).items() if k not in files},
        **local_domain(cfg, isource),
        **files,
        source_height=height,
        tau=list(tau) if tau is not None else cfg.angles(),
        taumin=None,
        taumax=None,
        nb_tau=None,
        frequencies=cfg.freqs(),
    )


def namelist_keys(cfg: PropagationConfig, isource: int, params: dict | None = None) -> set[str] | None:
    """Keys written in ``input.nml``: the ``wape`` keys of the input file, the keys set per case
    and ``WapeInputs.required_keys``. The other keys keep the Fortran defaults.

    None (write every key) if the config was not read from a file/dict.
    """
    if cfg.wape_keys is None:
        return None
    per_case = {"source_height", "tau", "frequencies", *local_domain(cfg, isource), *(params or {})}
    return cfg.wape_keys | per_case | cfg.wape.required_keys


def tau_chunks(cfg: PropagationConfig) -> list[list[float]]:
    """Angles of each run of a case folder, split as given by ``cfg.launcher``."""
    angles = cfg.angles()
    n_split = cfg.launcher.n_tau_split(cfg.n_cases(), len(angles))
    return [chunk.tolist() for chunk in np.array_split(np.asarray(angles, dtype=float), n_split)]


def prepare_cases(cfg: PropagationConfig) -> list[Path]:
    """Write the namelist(s) and copy the executable in every case folder, then the launcher scripts.

    One ``input.nml`` per folder, or ``input_t<j>.nml`` per chunk of angles when the launcher splits
    ``tau`` (see :func:`tau_chunks`). Old ``input*.nml`` files of the folders are removed.
    Scripts: ``run.sh`` (``local``) or ``sims.txt`` + Slurm ``run.sh`` (``slurm_mare``).

    Returns:
        the list of case folders.
    """
    exe = cfg.executable_path()
    chunks = tau_chunks(cfg)
    dirs, runs = [], []
    for isource in range(len(cfg.source_positions())):
        for params in cfg.sweep_cases():
            keys = namelist_keys(cfg, isource, params)
            for height in cfg.heights():
                path = case_dir(cfg, isource, height, params)
                path.mkdir(parents=True, exist_ok=True)
                for old in path.glob("input*.nml"):
                    old.unlink()
                for j, tau in enumerate(chunks):
                    nml = path / ("input.nml" if len(chunks) == 1 else f"input_t{j}.nml")
                    write_namelist(case_inputs(cfg, isource, height, params, tau=tau), nml, keys=keys)
                    runs.append(nml)
                shutil.copy(exe, path / EXE_NAME)
                dirs.append(path)
    cfg.launcher.write(runs, cfg.work_path)
    logger.info("prepared %d WAPE runs (%d cases x %d tau chunks) in %s",
                len(runs), len(dirs), len(chunks), cfg.work_path)
    return dirs


def run_cases(cfg: PropagationConfig) -> None:
    """Run (``local``) or submit (``slurm_mare``) the cases written by :func:`prepare_cases`."""
    cfg.launcher.run(cfg.work_path)
