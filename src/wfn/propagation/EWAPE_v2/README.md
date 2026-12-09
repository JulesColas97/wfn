# EWAPE_v2

A copy of `../EWAPE` (same solver, same inputs and outputs). It has two changes.

## 1. Permittivity built on the fly (memory)
- **Before:** v1 stored `epsilon_eff(nz, nx)`, a complex array on the whole fine grid. It takes 16 B · nz · nx; at 2 kHz with dz_frac = 40 over 500 m, that is about 5 GB.
- **Now:** `flow_module::epsilon_column(ii, ...)` builds one range column, of size nz, when the march needs it:
  - in `X_row`;
  - for the starter bound `Xs`;
  - for the seabed jump `J_sb`.
- Memory is now O(nz). The cost in time is negligible.
- `init_fine_flow` only sets the per-frequency constants (absorption, sediment permittivity).
- External flow: the wind is interpolated bilinearly from the coarse 2D field, column by column. v1 used `interp_to_plane` on the full fine plane.

## 2. Vertical grid refined around the sea surface
New namelist keys (also in `EwapeInputs`):

| key | default | meaning |
|---|---|---|
| `dz_frac_surf` | 0 | points per air wavelength in the refined band; `<= dz_frac` gives the uniform grid of v1 |
| `surf_band` | 1 | m, band below `min(xi)` (and above `max(xi)` if `surf_band_top < 0`) |
| `surf_band_top` | -1 | m, band above `max(xi)` |
| `stretch` | 1.05 | ratio between neighbouring cells outside the band |

- **Spacing:** `h(z) = min(dz, dz_surf + (stretch-1) d(z))`, where `d` is the distance to the band. The spacing therefore changes geometrically by about `stretch` per cell.
- **Uniform zones:**
  - The bottom layer below z = -H (bottom PML or sediment) is uniform with spacing `h(-H)`. There is a node exactly at -H.
  - The top `pml_size` points are uniform at `dz`.
- **Operator:** the second derivative is the 3-point non-uniform stencil `2/(hm(hm+hp)), -2/(hm hp), 2/(hp(hm+hp))`. On a uniform grid this is exactly v1's operator.
- **Unchanged:** the IIM stencils already used distances. The Padé march only sees `sub/dia/sup`.
- **Grid search:** the source, `js`, the output interpolation and `reproject_previous_nodes` now find nodes by bisection (`interp_1D_mod::locate`).

**Use:** the band must reach the source height, e.g. `surf_band_top: 145` for z_s = 140 m. Only near-vertical waves in air enter the water (Snell window, about 13° from the vertical), so the whole air column between the source and the surface needs the fine spacing. Refining only near the interface does not reduce the error. See `studies/convergence/4_methods`.

## Other changes
- External wave: `xi_r`/`xi_rr` at the first and last ranges are now set. In v1 they were uninitialised (this changes column 1, the starter, a little).
- One line per frequency on stdout: `STATS freq= tau= nz= nx= time_s= vmhwm_MB= cross=`. VmHWM is the peak memory of the process so far.
- Interface crossing check: `init_fine_mesh` prints `cross` = max over x of |ξ'| dx / h(local z spacing at the interface), the number of z cells the interface crosses per range step. Above 2 it prints a `WARNING`: the first-order reprojection of the crossed nodes then fails (beams at the steep parts of the wave, e.g. r ≈ 290 m for wave_fc8_t0). Since cross = |ξ'| · dz_frac_surf / dx_frac, keep dx_frac ≥ |ξ'|max · dz_frac_surf / 2. See `studies/convergence/5_ratio`.

## Checks (local, `studies/convergence/4_methods`)
- With `dz_frac_surf` = 0, v2 gives the same result as v1 to about 1e-10 dB (flat and sinus surfaces, sand and absorbing seabeds).
- EWAPE (v1 and v2 alike) becomes unstable when the spacing at the interface goes down to λ_air/80 (about 4 mm at 1 kHz). Keep `dz_frac_surf <= 40`.

## Build
Same Makefile as v1: `make` or `make COMP=intel MACHINE=marenostrum`.

**Run `make clean` after changing a module.** The Makefile has no dependencies between modules, so objects compiled against an old module (e.g. `inputs_t`) are not rebuilt and the program reads garbage.
