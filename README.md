# FABM-PlankTOM

FABM-PlankTOM is a port of PlankTOM ocean biogeochemistry model for [FABM](https://fabm.net), the Framework for Aquatic
Biogeochemical Models. The same model can then run in any ocean host model that
supports FABM, from a single water column to the global ocean.

PlankTOM was originally written for the NEMO ocean model. This version tries to follow the NEMO
code closely, apart from the deliberate changes listed under
[Differences from NEMO PlankTOM](#differences-from-nemo-planktom).

The model is under active development: parameters and results can still
change.

## What the model includes

- **Six phytoplankton types:** diatoms, coccolithophores, nitrogen fixers,
  picophytoplankton, *Phaeocystis* and mixed phytoplankton.
- **Five zooplankton types:** protozoa, pteropods, mesozooplankton, crustacean
  macrozooplankton and gelatinous zooplankton.
- **Bacteria**, which break down organic matter.
- **Nutrient and carbon cycles:** carbon, nitrogen, phosphorus, silicon, iron
  and oxygen, with alkalinity and carbonate chemistry from
  [mocsy](https://github.com/jamesorr/mocsy).
- **Light** in two wavebands, shaded by the chlorophyll of each phytoplankton
  type.
- **Sinking particles** in three sizes, with aggregation, the dissolution of
  calcium carbonate and opal, and a simple sediment.
- **Optional inputs** from dust and rivers.

Each part is a separate FABM model, so a configuration can leave parts out.
The optional tracers of the NEMO version, such as DMS, nitrous oxide, methane,
CFCs and foraminifera, are not included.

## Get the code

```sh
git clone --recurse-submodules https://github.com/ruiying-ocean/fabm-planktom.git
```

mocsy is a git submodule. If you cloned without `--recurse-submodules`, run
`git submodule update --init`. Building needs a Fortran compiler, CMake 3.19 or
later and `m4`.

## Build it into a FABM host

FABM groups models into institutes, and the ocean model that runs them is
called the host. This repository provides an institute named `uea`, after the
University of East Anglia. Add these two options when you configure the host
with CMake:

```sh
-DFABM_EXTRA_INSTITUTES=uea -DFABM_UEA_BASE=/path/to/fabm-planktom
```

The model is tested in the two hosts below and in FABM's own Python driver.
Other FABM hosts build it the same way.

## Try it in a water column

`testcases/gotm` is a 500 m column of the subtropical North Atlantic for the
[General Ocean Turbulence Model](https://gotm.net) (GOTM). It needs no data
files: the weather is constant and the sunlight follows the seasons, so the
water mixes in winter, stratifies in summer, and the plankton bloom in spring.

```sh
git clone --recurse-submodules --branch v6.0.8 https://github.com/gotm-model/code.git gotm
cmake -S gotm -B build-gotm \
  -DFABM_EXTRA_INSTITUTES=uea \
  -DFABM_UEA_BASE=/path/to/fabm-planktom
cmake --build build-gotm

cd testcases/gotm
/path/to/build-gotm/gotm
```

A year takes a few seconds and writes daily means of every variable to
`output.nc`.

## Run it in a global ocean

[fabm-tmm](https://github.com/ruiying-ocean/fabm-tmm) runs FABM models on
transport matrices: the ocean circulation of a global model, computed in
advance, which makes runs of centuries affordable. Install it with
`FABMTMM_INSTITUTES="uea=/path/to/fabm-planktom"` set, and use
`testcases/fabm_tmm.yaml`, or `testcases/fabm_tmm_uvic.yaml` for the UVic
circulation.

## Configurations

The model is set up in YAML files under `testcases/`.
`testcases/fabm_0d.yaml` holds the full model and its parameters, translated
from the NEMO parameter file `namelist.trc.sms` in this repository. The files
for each host are generated from it, together with the small overlays in
`testcases/config`:

```sh
python tools/generate_configs.py
```

Change a parameter in `fabm_0d.yaml` or an overlay, not in a generated file.

## Tests

`tests/run_regression.py` runs the model in a box and checks it against a
stored 30-day run, checks that carbon, phosphorus, silicon and iron are
conserved, and tests many processes on their own. The
[technical notes](docs/technical_notes.md#regression-suite) explain how to
build what it needs.

## Differences from NEMO PlankTOM

The main deliberate changes are:

- carbonate chemistry from mocsy instead of the older OCMIP-style code;
- implicit sinking of particles, which stays stable at long time steps;
- iron scavenged by calcite and opal stays on the sinking particles;
- calcium carbonate dissolves at the rate the formula intends (in NEMO it
  effectively never dissolves);
- nitrogen that the nitrogen fixers take from N2 adds no alkalinity.

The [technical notes](docs/technical_notes.md#scientific-provenance-and-limitations)
list the smaller changes and the parts of the NEMO version that are not yet
reproduced.

## Documentation

[docs/technical_notes.md](docs/technical_notes.md) describes the model in
detail: its layout, the light, aggregation, burial, carbonate and iron schemes,
and how each host is set up.

## References

- Le Quéré, C. et al. (2016). Role of zooplankton dynamics for Southern Ocean
  phytoplankton biomass and global biogeochemical cycles. *Biogeosciences*, 13,
  4111–4133. https://doi.org/10.5194/bg-13-4111-2016 (PlankTOM10, with ten
  plankton types)
- Wright, R. et al. (2021). Role of jellyfish in the plankton ecosystem revealed
  using a global ocean biogeochemical model. *Biogeosciences*, 18, 1291–1320.
  https://doi.org/10.5194/bg-18-1291-2021 (PlankTOM11, which adds gelatinous
  zooplankton)
- Bruggeman, J. and Bolding, K. (2014). A general framework for aquatic
  biogeochemical models. *Environmental Modelling & Software*, 61, 249–265.
  https://doi.org/10.1016/j.envsoft.2014.04.002 (FABM)
- Orr, J. C. and Epitalon, J.-M. (2015). Improved routines to model the ocean
  carbonate system: mocsy 2.0. *Geoscientific Model Development*, 8, 485–499.
  https://doi.org/10.5194/gmd-8-485-2015 (mocsy)
