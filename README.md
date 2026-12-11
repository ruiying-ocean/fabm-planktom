# FABM-PlankTOM

PlankTOM is a global ocean biogeochemistry model built around plankton
functional types: groups of plankton that play different roles in the ocean's
carbon and nutrient cycles. This repository rewrites PlankTOM12 for
[FABM](https://fabm.net), the Framework for Aquatic Biogeochemical Models, so
the same model runs in any ocean model that supports FABM, from a single water
column to a global ocean. The NEMO version of PlankTOM is the reference;
where this port differs, it says so.

## What the model includes

- **Six phytoplankton types:** diatoms, coccolithophores, nitrogen fixers,
  picophytoplankton, *Phaeocystis* and mixed phytoplankton.
- **Five zooplankton types:** protozoa, pteropods, mesozooplankton, crustacean
  macrozooplankton and gelatinous zooplankton.
- **Bacteria**, which break down organic matter.
- **Nutrient and carbon cycles:** carbon, nitrogen, phosphorus, silicon, iron
  and oxygen, with alkalinity and carbonate chemistry from
  [mocsy](https://github.com/jamesorr/mocsy).
- **Sinking particles** in three sizes, with aggregation, the dissolution of
  calcium carbonate and opal, and a simple sediment.
- **Optional inputs** from dust and rivers.

Each part is a separate FABM model, so a configuration can leave parts out.

## Get the code

```sh
git clone --recurse-submodules https://github.com/ruiying-ocean/fabm-planktom.git
```

mocsy is a git submodule. If you cloned without `--recurse-submodules`, run
`git submodule update --init`. Building needs a Fortran compiler, CMake 3.19 or
later and `m4`.

FABM hosts build this repository as an extra institute named `uea`. Add these
two options when you configure the host with CMake:

```sh
-DFABM_EXTRA_INSTITUTES=uea -DFABM_UEA_BASE=/path/to/fabm-planktom
```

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
ocean transport matrices. Install it with
`FABMTMM_INSTITUTES="uea=/path/to/fabm-planktom"` set, and use
`testcases/fabm_tmm.yaml`, or `testcases/fabm_tmm_uvic.yaml` for the UVic
circulation.

## Configurations

The model is set up in YAML files under `testcases/`.
`testcases/fabm_0d.yaml` holds the full model and its parameters, translated
from the NEMO namelist `namelist.trc.sms`. The files for each host are
generated from it, together with the small overlays in `testcases/config`:

```sh
python tools/generate_configs.py
```

Change a parameter in `fabm_0d.yaml` or an overlay, not in a generated file.

## Tests

`tests/run_regression.py` runs the model in a box and checks it against a
stored 30-day reference, checks that carbon, phosphorus, silicon and iron are
conserved, and tests many processes on their own. The
[technical notes](docs/technical_notes.md#regression-suite) explain how to
build what it needs.

## Differences from NEMO PlankTOM

The port follows NEMO PlankTOM closely, with some deliberate changes, among
them:

- carbonate chemistry from mocsy instead of the older OCMIP-style code;
- implicit sinking of particles, which stays stable at long time steps;
- iron scavenged by calcite and opal stays on the sinking particles;
- calcium carbonate dissolves at the rate the formula intends (in NEMO it
  effectively never dissolves).

[docs/technical_notes.md](docs/technical_notes.md) describes these and the
rest of the model in detail: its layout, the light, aggregation, burial,
carbonate and iron schemes, and how each host is set up.

## License

FABM-PlankTOM is distributed under the [CeCILL v2.0 license](LICENSE), the
license of NEMO, from which this port derives. mocsy (`extern/mocsy`) keeps its
own MIT license.
