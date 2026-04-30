# FABM-UEA PlankTOM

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

The ported source terms are derived from the local `~/PlankTOM` routines and the
reduced PlankTOM box translation in that tree. The NEMO/TOP-specific parts are
not yet a line-for-line FABM port: river/atmospheric deposition forcing fields,
the global `bgcsed` external-input balancing correction, optional greenhouse-gas
tracers, and the original IOM diagnostics remain to be ported or mapped to
host/FABM equivalents.

`uea/planktom_optics` follows the FABM-PISCES optics pattern. It consumes total
chlorophyll, surface shortwave radiation, ice fraction, and turbocline depth,
then publishes `etot` PAR for `uea/planktom` through:

```yaml
coupling:
  etot: optics/etot
```

The earlier working biological core is still available as:

```yaml
model: uea/planktom_reduced
```

That reduced model is based on the local `~/PlankTOM` sources and the reduced
PlankTOM box translation in that tree. It includes the main nutrient, detritus,
bacteria, zooplankton, phytoplankton carbon, and phytoplankton iron dynamics,
but not the full carbonate/gas/sediment machinery.

## Build With FABM

Configure FABM with this repository as the UEA institute:

```sh
cmake -S ~/FABM -B build-uea-planktom \
  -DFABM_INSTITUTES=uea \
  -DFABM_UEA_BASE=/Users/vhf24tbu/fabm-planktom
cmake --build build-uea-planktom --target fabm
```

To keep the default FABM institutes and add UEA, use `-DFABM_EXTRA_INSTITUTES=uea` instead of replacing `FABM_INSTITUTES`.

Example FABM configurations are provided in `testcases/fabm.yaml` and
`testcases/fabm-reduced.yaml`.

The full-state smoke test is:

```sh
cd testcases
../build-uea-planktom/test_host --nodiag
```
