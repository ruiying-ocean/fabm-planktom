# FABM-PlankTOM

FABM-PlankTOM is an external FABM institute named `uea`. It expresses the
PlankTOM food web and biogeochemistry as composable FABM submodels.

There is intentionally no longer a monolithic `uea/planktom` model. Use one of
the complete configurations:

- `testcases/fabm.yaml`: full default configuration with optics
- `testcases/fabm_0d.yaml`: self-contained 0D configuration
- `testcases/0d_conservation/fabm.yaml`: closed-system conservation case

All implemented PlankTOM coefficients use the single parameter set in
`namelist.trc.sms`. `fabm_0d.yaml` is its canonical FABM translation;
`fabm.yaml` adds host forcing and optics, while the conservation case only
disables sinking and external Fe input. Legacy `rn_kmpphy` values are divided
by 122 because FABM carries phosphate as mol P L-1 rather than the namelist's
mol C-equivalent L-1.

The full configuration contains the original 43 pelagic state variables plus
10 sediment pools.

## Model layout

| FABM model | Responsibility |
| --- | --- |
| `uea/tracer` | DIC, DIN, PO4, silicate, dissolved Fe, DOC, O2, alkalinity |
| `uea/phytoplankton` | One configurable phytoplankton PFT per instance |
| `uea/zooplankton` | One configurable zooplankton PFT and grazing matrix per instance |
| `uea/bacteria_planktom` | Bacterial state, remineralisation, respiration and nutrient regeneration |
| `uea/pom` | Small, large and huge particle states, sinking and sediment deposition |
| `uea/aggregation_planktom` | DOC/POC/GOC aggregation and particle-Fe transfers |
| `uea/silica_dissolution_planktom` | Water-column DSi dissolution |
| `uea/iron_planktom` | Baseline ligand/scavenging Fe chemistry |
| `uea/iron_pisces` | Optional PISCES-style Fe chemistry |
| `uea/carbonate_planktom` | Carbonate speciation and CO2 exchange |
| `uea/oxygen_planktom` | O2 air-sea exchange |
| `uea/caco3_dissolution_planktom` | Calcite and aragonite dissolution |
| `uea/sediment_planktom` | Benthic pools and sediment remineralisation |
| `uea/planktom_optics` | Two-band, PFT-resolved light attenuation |
| `uea/turbocline` | Mixed-layer depth from vertical diffusivity |
| `uea/dust` / `uea/river` | Optional external dust and river inputs |

Each biological PFT owns its state and applies its own source-minus-sink
terms. Cross-model transfers use FABM state dependencies and aggregate
variables. The selected iron backend reads bacterial Fe demand and aggregated
zooplankton Fe regeneration before applying the shared dissolved-Fe limiter.

Optics is coupled directly to each phytoplankton instance:

```yaml
instances:
  optics:
    model: uea/planktom_optics
    coupling:
      chl_dia: dia/ch
      chl_mix: mix/ch
      chl_coc: coc/ch
      chl_pic: pic/ch
      chl_pha: pha/ch
      chl_fix: fix/ch

  dia:
    model: uea/phytoplankton
    parameters:
      diatom: true
    coupling:
      par: optics/etot
```

Optional PlankTOM tracers such as CFC11, DMS, N2O, CH4, preindustrial DIC and
foraminifera remain outside the current scope. NEMO/TOP transport is supplied
by the FABM host. The global `bgcsed` external-input balancing correction and
the original IOM diagnostics are not reproduced.

## Build

Configure FABM with this repository as the UEA institute:

```sh
cmake -S ~/FABM -B build-uea-planktom \
  -DFABM_INSTITUTES=uea \
  -DFABM_UEA_BASE=/path/to/fabm-planktom
cmake --build build-uea-planktom --target fabm
```

Use `-DFABM_EXTRA_INSTITUTES=uea` instead when the default FABM institutes
should also be built.

To build the FABM host emulator:

```sh
cmake --build build-uea-planktom --target test_host
```

`test_host -s` also needs an `environment.yaml`; FABM provides an example at
`util/developers/environment.yaml`.

## Validation

The closed 30-day conservation case exercises interior, surface and bottom
routines:

```sh
cd testcases/0d_conservation
../../build-fabm0d/fabm0d
python analyse_conservation.py
```

Expected behavior is roundoff-level C/P/Si conservation, a small positive N
change from diazotrophic N2 fixation, and the documented implicit-biomass Fe
change.

`testcases/run_0d.py` provides a small pyfabm integration using
`testcases/fabm_0d.yaml`.

### Automated regression suite

Build the pyfabm library, then run:

```sh
PYTHONPATH=/path/to/FABM/src python tests/run_regression.py
```

The script automatically finds `build-pyfabm/lib/libfabm_0d_uea`, checks that
the generated configuration is current, loads all three canonical
configurations, compares the complete 30-day hourly trajectory with the
versioned namelist-derived reference, checks closed-system conservation,
starts the PISCES iron backend, and runs `build-uea-planktom/test_host` when
present.
Use `--library` or `FABM_PLANKTOM_LIBRARY` for a library built elsewhere, and
`--skip-host` when only pyfabm checks are wanted.

Only update the trajectory after reviewing an intentional numerical change:

```sh
PYTHONPATH=/path/to/FABM/src python tests/run_regression.py --update-reference
```

`testcases/fabm_0d.yaml` is the canonical full-community model graph.
`fabm.yaml` is rendered from it with the host/optics overlay:

```sh
python tools/generate_configs.py
python tools/generate_configs.py --check
```

The namelist also contains controls for DMS, N2O, C14, foraminifera,
host-side diagnostics, sedimentary Fe release, and variable GOC sinking that
are outside the currently implemented FABM model set.

## Using a different iron backend

The biology is independent of the Fe chemistry implementation. Replace:

```yaml
iron:
  model: uea/iron_planktom
```

with:

```yaml
iron:
  model: uea/iron_pisces
```

and supply the PISCES parameters while retaining the common couplings to
`fer`, particle Fe, `bacteria/ubafer`, and `bacteria/rbafer`.

Constant atmospheric dissolved Fe is configured on the selected iron instance:

```yaml
iron:
  parameters:
    iron_source: 5.0e-13       # mol Fe m-2 d-1
```

For a time-varying flux, let the host provide the optional
`iron/iron_deposition_flux` dependency in mol Fe m-2 s-1. The separate
`uea/dust` model already applies its own Fe, Si and P deposition and should
not also be coupled through this dependency.

## Using fabmos/TMM

The conda-installed `fabmos` libraries normally do not contain this external
institute. Rebuild fabmos with:

```ini
# setup.cfg in the fabmos source tree
[build_ext]
cmake_opts=-DFABM_EXTRA_INSTITUTES=uea -DFABM_UEA_BASE=/path/to/fabm-planktom
force=1
```

```sh
pip install --force-reinstall --no-deps .
```

For TMM, start from `testcases/fabm.yaml`. Remove the `avt` constant when the
runner supplies `vertical_tracer_diffusivity`, and let the host provide wind,
ice, shortwave radiation and atmospheric pressure. The particle transport
timestep must be short enough for the configured POM sinking velocities; the
POM model applies a CFL safety cap when it is not.

## Scientific provenance and limitations

Source terms are derived from the local NEMO PlankTOM routines and use
FABM-PISCES as the architectural reference. The modular migration preserves
the previous FABM coordinator trajectory to floating-point roundoff in the
30-day 0D regression.

This is not yet a line-for-line NEMO reproduction. Important differences
include constant rather than ballast-dependent particle sinking, a configured
turbulence proxy for aggregation, omitted sea-ice-enhanced crustacean
recruitment and coastal benthic Fe input, and several deliberate
element-conservation corrections. These should be treated as science-parity
work, separate from the completed state-ownership migration.
