# FABM-PlankTOM technical notes

Details behind the [README](../README.md): how the model is put together, where
it departs from NEMO PlankTOM on purpose, and how each host is set up.

## Model layout

| FABM model | Responsibility |
| --- | --- |
| `uea/tracer` | DIC, DIN, PO4, silicate, dissolved Fe, DOC, O2, alkalinity |
| `uea/phytoplankton` | One configurable phytoplankton PFT per instance |
| `uea/zooplankton` | One configurable zooplankton PFT and grazing matrix per instance |
| `uea/bgcnul` | Shared nutrient and biological donor nullity checks with paired corrections |
| `uea/bacteria_planktom` | Bacterial state, remineralisation, respiration and nutrient regeneration |
| `uea/pom` | Small, large and huge particle states, sinking and sediment deposition |
| `uea/aggregation_planktom` | DOC/POC/GOC aggregation and particle-Fe transfers |
| `uea/silica_dissolution_planktom` | Water-column DSi dissolution |
| `uea/iron_planktom` | Baseline ligand/scavenging Fe chemistry |
| `uea/carbonate_mocsy` | Carbonate speciation and CO2 exchange with mocsy |
| `uea/carbonate_planktom` | Former OCMIP-style carbonate chemistry, kept for comparison |
| `uea/oxygen_planktom` | O2 air-sea exchange |
| `uea/caco3_dissolution_planktom` | Calcite and aragonite dissolution |
| `uea/sediment_planktom` | Benthic pools and sediment remineralisation |
| `uea/planktom_optics` | Two-band, PFT-resolved light attenuation |
| `uea/turbocline` | Turbocline depth as NEMO's `zdfmxl`: top face of the first cell 0.2 degC from the surface cell |
| `uea/daylight` | Day length and the light over a day, for hosts whose shortwave is a 24-h mean (see Daily-mean light) |
| `uea/dust` / `uea/river` | Optional external dust and river inputs |

Each biological PFT owns its state and applies its own source-minus-sink
terms. Cross-model transfers use FABM state dependencies and aggregate
variables. The selected iron backend reads bacterial Fe demand and aggregated
zooplankton Fe regeneration before applying the shared dissolved-Fe limiter.

The models couple to the standard instance names (`din`, `pom_large`,
`bacteria`, the PFT names and so on) by default, so a configuration lists only
instances, parameters and initial values. Two kinds of coupling stay in the
YAML. The three `uea/pom` instances name their `bgcnul` tendencies and sediment
pools, because the generic particle model cannot know its size class. Each
phytoplankton instance names its light source, because the 0D setups have no
optics instance. A `coupling:` entry overrides any default, for example to use
an instance with a different name. `tests/data/couplings.yaml` lists every
default, and the regression suite checks it against the code.

Optics reads the chlorophyll of every phytoplankton instance by default; each
phytoplankton instance is pointed at its light field:

```yaml
instances:
  optics:
    model: uea/planktom_optics

  dia:
    model: uea/phytoplankton
    parameters:
      diatom: true
    coupling:
      par: optics/etot
```

Optional PlankTOM tracers such as CFC11, DMS, N2O, CH4, preindustrial DIC and
foraminifera remain outside the current scope. NEMO/TOP transport is supplied
by the FABM host. The original IOM diagnostics are not reproduced. NEMO's
`bgcsed`, which buries what rivers and dust add, needs sums over the whole
ocean and is applied by the host (see Burial of river and dust inputs).

## Parameters and configurations

All implemented PlankTOM coefficients use the single parameter set in
`namelist.trc.sms`. `fabm_0d.yaml` is its canonical FABM translation;
`fabm.yaml` adds host forcing and optics, while the conservation case only
disables sinking and external Fe input. Legacy `rn_kmpphy` values are divided
by 122 because FABM carries phosphate as mol P L-1 rather than the namelist's
mol C-equivalent L-1.

The repository-root `namelist.trc.sms` is the default parameter reference.
FABM hosts read the translated YAML configurations at runtime. When replacing
the namelist with a different parameter set, update `testcases/fabm_0d.yaml`
and regenerate the host configurations with `python tools/generate_configs.py`;
the regression suite checks the translated coefficients against the namelist.
The UVic configuration replaces the plankton and bacteria parameters with the
PRFE set in `testcases/config/uvic.yaml`, keeping its own `rn_remdsi`,
`rn_rembac`, `rn_denno3`, pteropod settings and zooplankton `rn_mlnzoo`; the suite
does not check those against a namelist.

The full configuration contains the original 43 pelagic state variables plus
10 sediment pools.

| Configuration | Use |
| --- | --- |
| `testcases/fabm_0d.yaml` | Canonical full model graph, self-contained for 0-D runs |
| `testcases/fabm.yaml` | Full model with optics and constant wind, ice and CO2 |
| `testcases/gotm/fabm.yaml` | GOTM water column (`testcases/gotm`) |
| `testcases/fabm_tmm.yaml` | Transport matrices, with dust |
| `testcases/fabm_tmm_uvic.yaml` | UVic transport matrices with the PRFE parameter set, rivers off |
| `testcases/fabm_tmm_noriver.yaml`, `fabm_tmm_closed.yaml` | UVic without rivers; closed (no external inputs) |
| `testcases/fabm_tmm_tom6_legacy.yaml` | TOM6 legacy parameters on the TMM |
| `testcases/0d_conservation/fabm.yaml` | Closed-system conservation case |

Every file except `fabm_0d.yaml` and the conservation case is generated from
`fabm_0d.yaml` and the overlays in `testcases/config` by
`tools/generate_configs.py`. Edit `fabm_0d.yaml` or an overlay, then:

```sh
python tools/generate_configs.py          # rewrite the generated files
python tools/generate_configs.py --check  # fail if any is stale
```

## Building and testing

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

### Regression suite

Build the 0-D pyfabm library under `build-pyfabm`:

```sh
cmake -S /path/to/FABM/src/drivers/python -B build-pyfabm \
  -DCMAKE_BUILD_TYPE=Release \
  -DFABM_INSTITUTES=uea -DFABM_UEA_BASE=/path/to/fabm-planktom \
  -DPYFABM_NAME=fabm_0d_uea -DPYFABM_DEFINITIONS=_FABM_DIMENSION_COUNT_=0 \
  -DPYFABM_DIR=/path/to/fabm-planktom/build-pyfabm/lib
cmake --build build-pyfabm
```

then run:

```sh
PYTHONPATH=/path/to/FABM/src python tests/run_regression.py
```

The script automatically finds `build-pyfabm/lib/libfabm_0d_uea`, checks that
the generated configuration is current, loads all three canonical
configurations, checks the models' default couplings against
`tests/data/couplings.yaml`, compares the complete 30-day hourly trajectory with the
versioned namelist-derived reference, checks closed-system conservation on `testcases/0d_conservation/fabm.yaml`
(roundoff-level C, P, Si and Fe, and a small rise in N from N2 fixation),
checks the mocsy carbonate chemistry against PyCO2SYS, and runs
`build-uea-planktom/test_host` when present.
Use `--library` or `FABM_PLANKTOM_LIBRARY` for a library built elsewhere, and
`--skip-host` when only pyfabm checks are wanted.

Only update the trajectory after reviewing an intentional numerical change:

```sh
PYTHONPATH=/path/to/FABM/src python tests/run_regression.py --update-reference
```

`testcases/run_0d.py` integrates `testcases/fabm_0d.yaml` in a box with
pyfabm and SciPy.

The namelist also contains controls for DMS, N2O, C14, foraminifera,
host-side diagnostics and sedimentary Fe release that
are outside the currently implemented FABM model set.

## Daily-mean light

The TMM, like NEMO PlankTOM with `ln_dm2dc` off, supplies shortwave as a 24-h
mean, and the saturating light response applied to that mean overstates growth
wherever light saturates. The `testcases/config/daily_mean_light.yaml`
overlay corrects for this by adding a `uea/daylight` instance. It is off in
every generated configuration, to match NEMO PlankTOM, and must be added to
opt in. It spreads the daily mean over the day as NEMO `sbcdcy` does, in
proportion to the cosine of the solar zenith angle, and every phytoplankton
instance then takes growth and chlorophyll synthesis as their daily means
(10-point quadrature gathered at dawn and dusk). Set `year_days` to the host's
year length: 360 for the TMM's prepared circulations. Leave the overlay out where the host
resolves the diurnal cycle (GOTM computing shortwave from the sun's position,
hourly forcing, NEMO with `ln_dm2dc`), or the day would be counted twice.
Without a `uea/daylight` instance phytoplankton use `par` as it is.

## NEMO 5 PISCES aggregation (optional)

`uea/aggregation_planktom` defaults to NEMO PlankTOM's `bgcsnk.F90` scheme,
where all DOC can aggregate and every DOC term needs turbulence. NEMO 5.0.2
PISCES (`p4zagg.F90`) lets only a colloidal part of DOC aggregate
(`rn_hmwdoc`, 0.3) and adds DOC aggregation by Brownian motion and
differential settling (`rn_ag8doc` to `rn_ag11doc`). These terms default to
off, so existing configurations are unchanged. Applied last over any
configuration, the `testcases/config/aggregation_nemo5.yaml` overlay sets all
of `p4zagg`'s constants, together with `p4zbio`'s factor of 0.01 below the
turbocline. That file also maps each parameter to its `p4zagg` term.

## Burial of river and dust inputs

`uea/sediment_planktom` returns everything that lands to the water, so river
and dust inputs accumulate unless the host buries as much. fabm-tmm does this
every step, like NEMO PlankTOM `bgcsed.F90`, when its run configuration has a
`burial` block: each group's global input is removed from its pools, the same
fraction everywhere. A pool smaller than the demand is emptied, and the run
log ends with what each group buried and lacked. With the rivers off only the
first two groups apply, without their `river/` inputs; names the model does not
have are refused.

```yaml
burial:
  silicon:
    inputs: {dust/si_dust_flux: 1, river/sil_river_flux: 1}
    pools: {sediment/sed_dsi: 1}
  organic:        # phosphorus in carbon units, C:P = 122
    inputs: {dust/p_dust_flux: 122, river/po4_river_flux: 122, river/poc_river_flux: 1}
    pools: {sediment/sed_poc: 1, sediment/sed_goc: 1, sediment/sed_hoc: 1}
  nitrogen:       # 16/122 is the nitrogen in POC and HOC; sed_gon holds GOC's
    inputs: {river/din_river_flux: 1, river/poc_river_flux: 0.13114754098360656}
    minus: {sediment/sed_poc: 0.13114754098360656, sediment/sed_hoc: 0.13114754098360656}
    pools: {sediment/sed_gon: 1}
  doc:            # bottom layer; 1000 turns mol L-1 x m into mol m-2
    inputs: {river/doc_river_flux: 1}
    pools: {doc/c: 1000}
  caco3:          # two alkalinity per CaCO3
    inputs: {river/dic_river_flux: 0.5}
    pools: {sediment/sed_cal: 1, sediment/sed_ara: 1}
  dic:            # bottom layer; the rest of the river carbon
    inputs: {river/dic_river_flux: 0.5, river/po4_river_flux: -122, dust/p_dust_flux: -122}
    pools: {dic/c: 1000}
```

This differs from NEMO on purpose. The demand is what the rivers and dust add
in that step, not an annual mean (and not 12 times the dust). Iron is not
buried: the total iron already falls in the UVic configuration. Nitrogen
includes the river POC nitrogen, which NEMO leaves out. DIC takes half of the
river DIC, where NEMO takes all of it and so removes more carbon than arrives.
Phosphorus released from sinking dust below the surface (`rn_fersub` above 0)
is not counted.

## CaCO3 dissolution

`uea/caco3_dissolution_planktom` and `uea/sediment_planktom` dissolve calcite
and aragonite at `rn_lyscal` (`rn_lysara`) × C × (1 − Ω)^`rn_lyoco3` per day.
NEMO PlankTOM raises the whole product to `rn_lyoco3`, so its CaCO3
effectively never dissolves, in the water column or in the sediment.

## Carbonate chemistry

`uea/carbonate_mocsy` computes pH, CO3, HCO3, the calcite and aragonite
saturation states and the air-sea CO2 flux with mocsy 2.4.1 (Orr and Epitalon
2015). It uses Millero (2010) K1 and K2, Dickson and Riley (1979) Kf and Lee et
al. (2010) total boron, and counts silicate and phosphate in total alkalinity.
NEMO PlankTOM uses OCMIP-style chemistry instead, which treats host
temperature as in situ and has no stated validity range below 2 °C;
`uea/carbonate_planktom` still provides it for comparison. mocsy converts the
host temperature to in situ according to `temperature_type`: `Tpot` (the
default, as the TMM supplies), `Tinsitu`, or `Tcsv` for pygetm hosts, which
supply conservative temperature. At 2 °C and 4000 dbar the calcite saturation
falls from 0.94 to 0.77, so CaCO3 dissolves more in the deep ocean.

## Iron chemistry

`uea/iron_planktom` follows NEMO PlankTOM's `feature/iron-budget` scheme:
ligand-controlled scavenging with the `rn_ligmin` minimum ligand, and a fraction
`rn_scaveff` of what each particle scavenges kept on that particle, the rest
lost. Unlike NEMO, calcite and opal keep their share too, on the large particles
that carry them; in NEMO it is lost, which made them the main deep-ocean iron
sink. Bacteria always return respired and surplus iron to dissolved iron, as
NEMO does with `ln_bacfer = .true.`.

Constant atmospheric dissolved Fe is configured on the iron instance:

```yaml
iron:
  parameters:
    iron_source: 1.2e-8        # mol Fe m-2 d-1, ocean-mean soluble dust Fe
```

For a time-varying flux, let the host provide the optional
`iron/iron_deposition_flux` dependency in mol Fe m-2 s-1. The separate
`uea/dust` model already applies its own Fe, Si and P deposition and should
not also be coupled through this dependency. The TMM configurations therefore
set `iron_source` to zero.

The coastal release of iron follows NEMO PlankTOM (`trcini_planktom.F90`):
`rn_sedfer` per unit sea-floor area, at full strength down to 125 m and
decreasing below. It acts wherever the host provides the optional
`iron/coastal_sediment_fraction` dependency, the sea-floor area within each
cell as a fraction of cell area (`bathy` in NEMO's `bathy.orca.nc`). Without
that input there is no release. The amount is available as the diagnostic
`iron/sedfer`.

## GOTM

The README gives the build and run steps. On macOS with Homebrew NetCDF, set
`LIBRARY_PATH=/opt/homebrew/lib` if the link step cannot find `netcdf`.

One year takes a few seconds and writes daily means of every variable to
`output.nc`. `gotm.yaml` has configuration version 6, for the GOTM 6 release.
GOTM's development branch reads version 7: change the `version` line, nothing
else differs. `fabm.yaml` is generated from the 0-D graph by
`tools/generate_configs.py` with `testcases/config/gotm.yaml`, which lets GOTM
supply the wind speed. GOTM resolves the diurnal cycle, so the daily-mean
light overlay does not apply. All tracers start uniform with depth, from the
values in the 0-D graph.

## Transport matrices (fabmos runner)

fabm-tmm (https://github.com/ruiying-ocean/fabm-tmm) is the main
transport-matrix driver; see its README. `tools/run_tmm_uvic.py` is the older
UVic runner built on fabmos, kept for comparison.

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

For TMM, use `testcases/fabm_tmm.yaml`, or `testcases/fabm_tmm_uvic.yaml`
for the UVic matrices. Its river instance is off (`use: false` in
`testcases/config/uvic.yaml`); remove that line to read the UVic river
forcing, and the runner skips that forcing while it is off. These let the host provide wind,
ice, shortwave radiation and atmospheric pressure, and expose the external
flux dependencies. POM sinks by a top-down backward-Euler sweep over
`maximum_time_step`, which must be the step the host takes. The large particle
and everything it carries sink at NEMO's density-dependent speed (`rn_sisgoc`,
`rn_siegoc`, `rn_snkmax`; `ws` is the minimum), POC and HOC at the constant `ws`.
For every enabled particle element, the outgoing interface flux is also capped
so that the pool keeps its configured floor. The exact
bottom outflow is passed to both sediment deposition and its same-step
remineralisation cap.

The UVic runner takes fabmos' plain explicit Euler biogeochemical step.
`uea/bgcnul` keeps the source terms from exhausting a tracer within that
step. The host's transport matrices are not monotone and do produce negative
values. With FABM's repair on (the default), fabmos clips those after every
transport step and rescales each tracer so that its global content is
unchanged, as NEMO's `trc_rad` does. The runner refuses to start with a
fabmos that does not have this repair.

The runner reads the sea-floor fraction for the coastal release of iron from
`BiogeochemData/PlankTOM_BATHY_UVic.nc` in the TMM configuration. Make that
file once from NEMO's `bathy.orca.nc`:

```sh
python tools/make_coastal_fraction.py /path/to/bathy.orca.nc /path/to/UVicOSUpicdefault
```

The runner starts nitrate, phosphate, silicate and oxygen from the World Ocean
Atlas 2018, DIC and alkalinity from the pre-industrial GLODAPv2.2016b mapped
climatology, and dissolved iron from the data-driven climatology of Huang,
Tagliabue & Cassar (2022), as NEMO PlankTOM does, read from
`BiogeochemData/PlankTOM_INIT_UVic.nc`. All other state variables start from
the uniform values in the FABM configuration. Make the file once with:

```sh
python tools/make_initial_state.py /path/to/WOA18 /path/to/GLODAPv2.2016b_MappedClimatologies /path/to/Huang2022_fe.nc /path/to/UVicOSUpicdefault
```

Every configuration starts dissolved organic carbon at 3 umol/L, near the
level the model settles at. From the former 50 umol/L the excess was
respired within two years, which cost 64 umol/L of oxygen everywhere and
released its nitrogen and phosphorus as nutrients.

`--save-restart` writes the final state and `--restart` continues from it,
with results identical to an uninterrupted run. `--bgc-timestep 14400` is
about 1.5 times as fast on a cluster as the default 7200 s and changes nutrients
and oxygen by less than 0.3 %. `--bgc-timestep 28800`, equal to the UVic
transport step, is another 1.5 to 2.4 times as fast; after 100 years it
differs from 14400 s by at most 2 % in global plankton, nutrients and oxygen,
with gyre coccolithophores 7 % and subtropical surface chlorophyll 10 % lower.
A change of step shifts the plankton types, which had not settled five years
after it, so keep one step throughout a run; `tools/hali_tmm_uvic.job` uses
28800 s.

Run ten UVic years on eight ranks with:

```sh
mpirun -n 8 python tools/run_tmm_uvic.py /path/to/UVicOSUpicdefault output.nc --years 10
```

## Scientific provenance and limitations

Source terms are derived from the local NEMO PlankTOM routines and use
FABM-PISCES as the architectural reference. The current modular trajectory is
pinned by the 30-day 0D regression.

The optional `uea/bgcnul` model implements the NEMO nullity sequence through
all particle-element checks represented by this port. It first applies the
shared PO4 -> DIN -> Fe production limits across all six phytoplankton groups,
then protects phytoplankton C/Fe/chlorophyll, dissolved and biogenic Si, all
five zooplankton groups, DOC, bacteria, POC/GOC/HOC, GON, SFE/BFE/UFE, DSI,
calcite and aragonite over the host's maximum timestep. Process instances
publish raw rates; `bgcnul` adds limited-minus-raw corrections to every paired
prey, predator, particle, dissolved and carbonate tendency. The particle
masks share the zoo-DOC-bacteria fixed point because grazing, fecal production
and bacterial growth couple those donor budgets.

The zoo replay intentionally recalculates growth efficiency, fecal production
and dissolved regeneration after a grazing rate is limited. The original NEMO
routine leaves those derived arrays stale at this point; recalculation is
required by the modular FABM ownership graph to preserve elemental transfers.
Diatom Si uptake likewise follows the already resource-limited carbon growth
before receiving its independent dissolved-Si cap. Unlike the cell-local NEMO
routine, sinking remains in the POM column owner: `bgcnul` publishes each
final non-transport particle-element tendency, and POM limits each outgoing
interface against that tendency plus the actual incoming flux. This preserves
the configured floors and paired bottom inventories without duplicating
transport inside `bgcnul`.

The bacterial correction includes the Fe-supply reconciliation from NEMO
PlankTOM commit `c8a5bfd`: particle-Fe remineralisation removed by donor
limiting is also removed from dissolved-Fe regeneration. Bacterial respiration
returns its implicit biomass Fe to the dissolved pool. Regression checks
cover Fe-rich particles in all three size classes and require closed-system
Fe conservation at the same tolerance as C/P/Si.

This is not yet a line-for-line NEMO reproduction. Important differences
include implicit rather than CFL-limited explicit particle sinking, aggregation
turbulence from the mixed-layer depth where the host has no diffusivity (TMM;
`rn_turbmin` in cells below it, as PISCES `p4zbio`), omitted sea-ice-enhanced crustacean
recruitment, and several deliberate element-conservation corrections. Remaining `bgcnul` parity work includes
same-step surface inputs and joint bacterial/chemical Fe priorities. These
should be treated as science-parity work, separate from the completed
state-ownership migration.

`bgcnul` caps water-column denitrification at the DIN left after every other
process (diagnostic `scale_denit`). Where O2 and nitrate are both used up, the
rest of the respiration still runs, as sulfate reduction would, and releases
DIC and PO4 without consuming O2 or nitrate and without an alkalinity credit. NEMO PlankTOM
stops all respiration there instead.

Nitrogen that the fixers take from N2 adds no alkalinity, because no nitrate is
taken up. NEMO PlankTOM's `main` branch counts it as nitrate uptake
(`bgcbio.F90`), which adds one alkalinity per N fixed.
