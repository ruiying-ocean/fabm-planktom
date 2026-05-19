# FABM-PlankTOM

This repository is an external FABM institute named `uea`.

The current model entry point is:

```yaml
model: uea/planktom
```

The PISCES-style light and mixed-layer helpers are also available:

```yaml
model: uea/planktom_optics
model: uea/turbocline
```

`uea/planktom` is the full-state port target. It registers the 43-tracer
PlankTOM set from `par_planktom.F90` and runs a FABM-native biological
source-minus-sink core for nutrients, detritus, bacteria, zooplankton,
phytoplankton carbon, phytoplankton iron, chlorophyll, biogenic silica, oxygen,
DIC, alkalinity, calcite, aragonite, and large-particle nitrogen. It also
includes PlankTOM-style carbonate speciation and undersaturation-driven calcite
and aragonite dissolution, the PlankTOM `bgcflx` CO2/O2 air-sea exchange
formulation, and bottom sediment pools with PlankTOM sediment remineralisation.
Diagnostics include pH, hydrogen ion, carbonate, bicarbonate, calcite
saturation, aragonite saturation, CaCO3 dissolution, surface pCO2, dpCO2, CO2
and O2 air-sea fluxes, and gas-transfer velocities.
Optional PlankTOM tracers are intentionally out of scope for this port.

The ported source terms are derived from the local `~/PlankTOM` routines. The NEMO/TOP-specific parts are
not yet a line-for-line FABM port: river forcing fields,
the global `bgcsed` external-input balancing correction, optional greenhouse-gas
tracers, and the original IOM diagnostics remain to be ported or mapped to
host/FABM equivalents.

Atmospheric dust input can be coupled through optional surface dependencies on
`uea/planktom`: `dust_deposition_flux` in `kg m-2 s-1` supplies dissolved Fe and
silicate using the PlankTOM dust fractions and `rn_fersol`/`rn_silsol`, while
`iron_deposition_flux` in `mol Fe m-2 s-1` supplies dissolved Fe directly. The
scalar `iron_source` parameter remains available as a constant dissolved Fe
fallback in `mol Fe m-2 d-1`.

`uea/planktom_optics` follows the FABM-PISCES optics pattern. It consumes total
chlorophyll, surface shortwave radiation, ice fraction, and turbocline depth,
then publishes `etot` PAR for `uea/planktom` through:

```yaml
coupling:
  etot: optics/etot
```

## Build With FABM

Configure FABM with this repository as the UEA institute:

```sh
cmake -S ~/FABM -B build-uea-planktom \
  -DFABM_INSTITUTES=uea \
  -DFABM_UEA_BASE=/Users/vhf24tbu/fabm-planktom
cmake --build build-uea-planktom --target fabm
```

To keep the default FABM institutes and add UEA, use `-DFABM_EXTRA_INSTITUTES=uea` instead of replacing `FABM_INSTITUTES`.

An example FABM configuration is provided in `testcases/fabm.yaml`. Every PlankTOM
parameter (zoo grazing, phyto growth, prey preferences, etc.) is configured through
this YAML; `testcases/fabm_jt02.yaml` and `testcases/fabm_jt03.yaml` ship the JT02
and JT03 namelist regimes as full presets. `fabm.yaml` itself omits the regime block,
so its built-in defaults reproduce JT03.

The full-state smoke test is:

```sh
cd testcases
../build-uea-planktom/test_host --nodiag
```

## Run With TMM (Offline Transport via fabmos)

PlankTOM can be advanced offline using the [Transport Matrix Method](http://kelvin.earth.ox.ac.uk/spk/Research/TMM/) through the `fabmos.transport.tmm` driver. The conda-installed `fabmos` ships pre-built FABM libraries that do *not* include the `uea` institute, so a from-source rebuild is required.

### One-time setup

```sh
# Conda env with fabmos + mpi4py + Fortran toolchain
mamba create -n fabmos -c conda-forge -c bolding-bruggeman fabmos mpi4py gfortran cmake
mamba activate fabmos

# Source-tree clone of fabmos (must include extern/fabm submodule)
git clone https://github.com/BoldingBruggeman/fabmos.git ~/fabmos
cd ~/fabmos
git submodule update --init --recursive
```

### Build fabmos with the `uea` institute

Use the canonical fabmos workflow ([Build from source](https://github.com/BoldingBruggeman/fabmos/wiki/Build-from-source)): drop a `setup.cfg` in the fabmos clone with the FABM institute knobs, then plain `pip install`.

```ini
# ~/fabmos/setup.cfg
[build_ext]
cmake_opts=-DFABM_EXTRA_INSTITUTES=uea -DFABM_UEA_BASE=/path/to/fabm-planktom
force=1
```

```sh
cd ~/fabmos
pip install --force-reinstall --no-deps .
```

This rebuilds the three FABM libraries (`libfabm_tmm.dylib`, `libfabm_gotm.dylib`, `libfabm_hz_only.dylib`) shipped inside the `fabmos` Python package, with the `uea` institute compiled in. Pip's PEP 517 build isolation provisions `setuptools` automatically — no source modification, no manual `setuptools` install needed. After rebuilding, `uea/planktom`, `uea/planktom_optics`, and `uea/turbocline` are all registered in `libfabm_tmm`.

### Get a TM configuration

Download a transport-matrix config from <http://kelvin.earth.ox.ac.uk/spk/Research/TMM/TransportMatrixConfigs/> (e.g. `UVicOSUpicdefault` or `MITgcm_ECCO_v4.5deg`). It should provide:

- `grid.mat`, `config_data.mat`
- `Matrix1/` (transport matrices)
- `GCM/Theta_gcm.mat`, `GCM/Salt_gcm.mat`, `GCM/FreshWaterForcing_gcm.mat`
- `BiogeochemData/wind_speed.mat`, `BiogeochemData/ice_fraction.mat`

### FABM yaml for TMM

Use a stripped-down version of `testcases/fabm.yaml`. Drop the `avt:` (`vertical_tracer_diffusivity`) instance — the runner supplies it from temperature stratification. `wind_speed`, `ice_area_fraction`, and `surface_downwelling_shortwave_flux` are supplied automatically by the TMM driver from `BiogeochemData/` and from `awex` solar geometry; you can leave the `surface_constant` placeholders for `wind`, `ice`, `atmospheric_co2` in place (TMM forcing takes precedence) or remove them for cleanliness.

### Runner script

```python
# PlankTOM.py — run alongside the TM config files
import os, cftime
import numpy as np
import fabmos, fabmos.transport.tmm

calendar = "360_day"
domain = fabmos.transport.tmm.create_domain(".")
sim = fabmos.transport.tmm.Simulator(domain, calendar=calendar, fabm="fabm_planktom.yaml")

# Stratification-derived Kz (PlankTOM turbocline uses this for MLD)
temp = fabmos.transport.tmm.get_mat_array(
    "GCM/Theta_gcm.mat", "Tgcm", domain._grid_file,
    times=fabmos.transport.tmm.climatology_times(calendar))
Kzval = np.where(temp.values < temp.values[:, :1, :, :] - 0.5, 1e-5, 1e-3)
Kz = fabmos.transport.tmm._wrap_ongrid_array(
    Kzval, domain._grid_file, times=fabmos.transport.tmm.climatology_times(calendar))
sim.fabm.get_dependency("vertical_tracer_diffusivity").set(
    Kz, on_grid=fabmos.input.OnGrid.ALL, climatology=True)
sim.fabm.get_dependency("surface_air_pressure").set(101325.0)

# Optional atmospheric dust/Fe deposition. Use one of these if the TM config
# provides a gridded field; `iron_source` in the FABM YAML remains a constant
# fallback/additional Fe source.
# sim.fabm.get_dependency("dust_deposition_flux").set(
#     dust, on_grid=fabmos.input.OnGrid.ALL, climatology=True)
# sim.fabm.get_dependency("iron_deposition_flux").set(
#     Fe_adep, on_grid=fabmos.input.OnGrid.ALL, climatology=True)

out = sim.output_manager.add_netcdf_file(
    "output.nc", interval=30, interval_units=fabmos.TimeUnit.DAYS, save_initial=False)
out.request(*sim.fabm.state_variables, time_average=True)

start = cftime.datetime(2000, 1, 1, calendar=calendar)
stop  = cftime.datetime(2002, 1, 1, calendar=calendar)
sim.start(start, timestep=7200, transport_timestep=28800)
while sim.time < stop:
    sim.advance()
sim.finish()
```

### Run

Serial:
```sh
python PlankTOM.py
```

MPI (recommended for global TM grids — domain decomposition over wet points):
```sh
mpiexec -n 8 python PlankTOM.py
```

Reference timing on UVic 2.8° (6,386 wet points, 19 levels): 2-yr integration takes ~4.5 min on 8 ranks (Apple M-series).

### Provenance

The `surface_air_pressure` dependency was added to `uea/planktom` in commit `eaf9a33` so TMM/host drivers can supply real surface pressure (Pa) following the PISCES `carbonate_chemistry`/`oxygen` pattern; without it the model falls back to `default_atm_pressure` (default 101325 Pa).


## Design principles

Three guidelines, applied as new code is added and old code is refactored.

### 1. Use FABM features instead of re-implementing them

FABM provides facilities that we should reach for before writing our own:

- `temporal_mean(id, period, resolution)` from `fabm_expressions` — running
  time-averaged dependencies. Used in `iron_pisces` to produce the daily-mean
  PAR needed for photolysis from the host's instantaneous PAR, without an
  external producer model or yaml coupling. This is the same pattern as
  `fabm-plus/extern/pisces/src/optics.F90:60`.
- Aggregate variables (`add_to_aggregate_variable`) for total C/N/P/Si/Fe/Chl
  bookkeeping, instead of bespoke summation in `do()` loops.
- Standard variables (`standard_variables%...`) for host-provided fields,
  rather than re-registering named dependencies that the host already supplies.
- `register_state_dependency` with `required=.false.` plus optional couplings,
  rather than `if (allocated(...))` guards inside `do()`.
- Built-in vertical operators (`vertical_mean`, `vertical_integral`) and
  surface/bottom routine kinds (`do_surface`, `do_bottom`, `do_column`)
  instead of replicating column logic inside `do()`.

When a built-in does the job, the model interface becomes self-contained: no
external producer is required, no coupling can go wrong, and the dependency
graph is unambiguous (see `iron_pisces` removing a latent circular dep this
way in commit `c1a969f`).

### 2. Prefer modular, decoupled components

The long-term goal is a configuration like *PlankTOM biology + PISCES
biogeochemistry* — wire `uea/planktom`'s plankton food web to PISCES'
carbonate, nitrification, and iron chemistry through yaml `coupling:` blocks,
without any source change. That requires each scientific process to be its
own FABM model with a clean contract:

- Own only what you produce. Read everything else through
  `register_state_dependency` / `register_dependency`.
- Publish rates as diagnostics; consumers integrate them. Don't bake
  consumer-side limiters or routing into the producer.
- Keep parameter scopes local. A `rn_*` parameter belongs to the model that
  uses it, not to a shared `planktom` block.
- Avoid implicit ordering. If a model needs another model's output, declare
  it; never rely on "biology runs before chemistry" being true.

Current good examples: `uea/pom` (owns particle state and sinking),
`uea/iron_planktom` / `uea/iron_pisces` (pluggable Fe chemistry backends),
`uea/planktom_optics`, `uea/turbocline`, `uea/river`. Current weak point:
`uea/planktom` is still a monolithic orchestration model — see `next.md` for
the split plan (sediment and carbonate are the cleanest next candidates).

### 3. Use fabm-pisces as the reference implementation

`fabm-plus/extern/pisces/` is a mature, well-factored FABM port of a real
biogeochemistry model. When uncertain about idiom, layout, or what FABM
feature to reach for, look there first. It demonstrates:

- One module per process (`iron.F90`, `nitrification.F90`,
  `nitrogen_fixation.F90`, `optics.F90`, `dom_remineralization.F90`,
  `calcite_dissolution.F90`, ...) — what our `next.md` refactor is aiming at.
- Heavy use of `fabm_expressions` (`temporal_mean`, vertical aggregators).
- Lean `do_column`/`do_surface`/`do_bottom` implementations driven by
  state dependencies.
- A `pisces_shared` module that holds only true constants and helpers,
  not state.

When porting NEMO PlankTOM behaviour, cross-check against the corresponding
fabm-pisces file as well as `~/PlankTOM/*.F90`. The science comes from NEMO;
the FABM idiom comes from fabm-pisces.

## TODO
small negative ufe value can't pass without repair
Riverin?
exponential temperature response?

Optional:
PISCES iron?
variable C:P ratio?
size-based parameters?
