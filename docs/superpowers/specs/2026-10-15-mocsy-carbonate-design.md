# mocsy carbonate chemistry for fabm-planktom: design

Date: 2026-10-15. Status: design approved in chat, spec awaiting review.

## Goal

Add the mocsy package (Orr and Epitalon 2015, GMD 8, 485-499) to fabm-planktom
as a new FABM model, `uea/carbonate_mocsy`. All testcases switch to it now.
Later it becomes the only carbonate solver, and the old one is deleted.

## Decisions

| Question | Decision |
|---|---|
| Transition shape | New model next to `uea/carbonate_planktom`, with the same output names. Every testcase points its `carbonate:` instance at it. The old model and kernel are deleted later, in a separate change. |
| Scope | mocsy computes both the water-column speciation and the surface air-sea CO2 flux. |
| Constants | Millero (2010) K1/K2, Dickson and Riley (1979) Kf, Lee et al. (2010) total boron. These are fixed in code, not parameters. |
| Source | Git submodule `extern/mocsy` from github.com/jamesorr/mocsy, pinned at tag v2.4.1 (commit 65ac49e). |

## Departure from NEMO PlankTOM

NEMO PlankTOM uses OCMIP-style chemistry, which `src/carbonate.F90` ports. That
code runs ten fixed-point iterations for [H+], treats host temperature as in
situ, ignores silicate and phosphate alkalinity, and has no stated validity
range for its constants. The port moves to mocsy because:

- its pH solver (Munhoven 2013, SolveSAPHE) brackets the root and converges for any non-negative alkalinity;
- it converts potential temperature to in-situ temperature, and the TMM host passes potential temperature;
- it includes silicate and phosphate in total alkalinity;
- the Millero (2010) constants are valid from 0 to 50 °C, so they cover deep and polar water below 2 °C;
- it is a maintained, published library rather than code we maintain.

The README, the module header and the commit message state this departure.

## Build

- `extern/mocsy` is a git submodule. It is added in the top-level `.gitmodules`.
- `src/CMakeLists.txt` runs `m4 -DUSE_PRECISION=2` on `extern/mocsy/src/singledouble.m4`. The output goes into the build directory, not the source tree.
- The generated file, the 28 GSW sources and 22 mocsy sources are added to `fabm_models_uea`. The 22 mocsy sources are the 21 hand-written files in the `SOURCES` list of mocsy's own `Makefile`, plus `DNAD.f90`.
- These sources get their own properties: `Fortran_PREPROCESS ON`, the definition `USE_PRECISION=2`, and the include directory `extern/mocsy/src` for `DNADHeaders.h`. With gfortran they also get `-std=legacy -w`. They must not get `-fdefault-real-8`, because mocsy manages its own kinds.
- The sources go into `fabm_models_uea` itself, not a separate library. CMake does not pass an object library's objects on through another object library. FABM also installs `fabm_models_uea` into an export set that would reject an unexported static `mocsy` target.
- If `extern/mocsy/src/vars.f90` is missing, configure stops with a message that names `git submodule update --init`.

## Model `uea/carbonate_mocsy`

The model lives in a new file, `src/carbonate_mocsy.F90`. Its module is `uea_carbonate_mocsy` and its type is `type_uea_carbonate_mocsy`. It is registered in `src/uea_model_library.F90` under the name `carbonate_mocsy`.

### Inputs

| Input | Kind | Default coupling or source |
|---|---|---|
| `dic` (mol C L-1) | state dependency | `dic/c` |
| `tal` (mol eq L-1) | state dependency | `tal/tal` |
| `sil` (mol Si L-1) | state dependency, new | `sil/si` |
| `po4` (mol P L-1) | state dependency, new | `po4/p` |
| temperature, practical salinity, pressure (dbar) | optional standard variables | `default_*` parameters |
| wind speed, ice area fraction, xCO2 in air, surface air pressure | optional horizontal standard variables | `default_*` and `atmospheric_pco2` parameters |

Density is no longer an input, because mocsy computes in-situ density itself.

### Parameters

The model keeps the parameters of `uea/carbonate_planktom` under the same names and defaults, except `default_density`, which is removed. They are `default_temperature`, `default_salinity`, `default_pressure`, `default_wind_speed`, `default_ice_fraction`, `atmospheric_pco2` and `default_atm_pressure`.

One parameter is new. `temperature_type` takes `Tpot`, `Tinsitu` or `Tcsv` and defaults to `Tpot`. It is passed to mocsy's `optT` unchanged. The TMM host passes potential temperature and the GOTM/pygetm host passes conservative temperature.

### Fixed mocsy options

| Option | Value | Why |
|---|---|---|
| `optCON` | `mol/m3` | The tracers are in mol/L, so the wrapper passes them times 1000. mocsy divides by its own in-situ density. |
| `optP` | `db` | FABM pressure is in dbar. |
| `optK1K2` | `m10` | This is the constant-set decision above. |
| `optKf` | `dg` | Same. |
| `optB` | `l10` | Same. |
| `optGAS` | `Pinsitu` | This is mocsy's default. |
| `optS` | `Sprc` | The hosts pass practical salinity. |

### Water column (`do`)

For each point, the wrapper calls mocsy `vars` with N = 1. It publishes the same diagnostics as `uea/carbonate_planktom`:

| Name | Value | Unit |
|---|---|---|
| `pH` | mocsy pH on the total scale | 1 |
| `hi` | 10**(-pH) | mol kg-1 |
| `co3` | mocsy co3 / 1000 | mol L-1 |
| `hco3` | mocsy hco3 / 1000 | mol L-1 |
| `omega_cal` | mocsy OmegaC | 1 |
| `omega_ara` | mocsy OmegaA | 1 |

The unit of `hi` changes from the old model's mol L-1 to mol kg-1, because that is what 10**(-pH) gives. Nothing in the repo reads `hi`.

### Surface (`do_surface`)

- mocsy `pistonvel(wind, ice)` gives kw660. The formula is the same as PlankTOM's: 0.251 U² (1 - ice).
- mocsy `flxco2` gives the air-to-sea CO2 flux in mol m-2 s-1, with xCO2 in ppm and Patm in atm. Its `dz1` argument only scales the `co2ex` output, which is not used, so 1 m is passed.
- The DIC surface flux is `co2flux / 1000`, which is in mol C L-1 m s-1.
- The surface diagnostics are `pco2` (µatm), `dpco2` (µatm) and `co2_flux` (mol C m-2 s-1, positive into the water).
- `kgco2` is dropped. `flxco2` applies the Schmidt number internally and does not return the velocity, and nothing in tools or tests reads it.

### Input guards

- mocsy zeroes negative salinity, alkalinity, silicate and phosphate by itself.
- mocsy returns 1e20 for every output when DIC is zero or below, which is its land-point convention. The wrapper therefore passes `max(1000*dic, rtrn)` as DIC. This floor applies only to the chemistry input, and the tracer is not changed.
- No other failure branch is needed. SolveSAPHE always has a root for non-negative alkalinity.

## Configuration changes

- The `carbonate:` instance switches to `model: uea/carbonate_mocsy` in `testcases/fabm.yaml`, `fabm_0d.yaml`, `fabm_tmm.yaml`, `fabm_tmm_uvic.yaml`, `bats/fabm.yaml` and `0d_conservation/fabm.yaml`, and `default_density` is removed. In `fabm_tmm_uvic.yaml` only the carbonate block is edited, so the user's uncommitted edits there stay as they are. `testcases/bats/` is untracked, so its edit is made but not committed.
- `tests/data/couplings.yaml` gains `sil: sil/si` and `po4: po4/p` under `carbonate`.
- `README.md` lists the new model in its model table, notes the NEMO departure, and gives the submodule step for new clones and the HALI deploy.

## Testing

1. **Build.** `make` in `build-uea-planktom`, then rebuild `build-pyfabm`. Both must compile with mocsy included.
2. **Reference values.** A new regression check runs `uea/carbonate_mocsy` at fixed states with `temperature_type: Tinsitu`. One state is at the surface and one is at 4000 dbar. The check compares pH, CO3, omega_cal and omega_ara against PyCO2SYS, an independent implementation, set to the same constants. The reference numbers are generated once in a throwaway virtual environment in the session scratchpad and hardcoded in the test, together with the PyCO2SYS version that produced them. The tolerances are pH within 0.002 and the other three within 0.5 %. They will be tightened if the agreement allows.
3. **Conservation.** `check_conservation` on `testcases/0d_conservation/fabm.yaml` must keep C, Si and P at machine epsilon.
4. **Old vs new.** A short 0-D or TMM run is made with each model on the same configuration. It reports the differences in surface pCO2 and pH, in omega_cal at depth, and the cost per step.
5. **Full suite.** The full regression suite runs. Trajectory baselines that change are regenerated from a git worktree of the reference commit, never trusted from older `.npz` files.

## Risks

- **Cost.** `vars` solves pH three times per point, because it always computes the Revelle factor with two extra solves. `flxco2` repeats this at the surface. The cost per step is measured in testing step 4 and reported before HALI runs switch over. If the cost matters, the fallback is to call mocsy's `constants` and `varsolver` directly and copy the unit and temperature handling of `vars` into the wrapper. That is more wrapper code, so it is not the first choice.
- **Deploy.** The HALI ssh-push deploy does not carry submodule content. Each deploy needs `git submodule update --init` on HALI, which fetches from GitHub over https. The fabmos pip build compiles the uea sources, so the submodule must be checked out before `pip install`.
- **CMake version.** `Fortran_PREPROCESS` needs CMake 3.18 or later. The local version is 4.4.4. The CMake that the fabmos pip build uses on HALI has not been checked yet.
- **Trajectories.** Every testcase changes by design. The largest shift is expected in deep omega_cal, from the conversion of potential to in-situ temperature and the constants below 2 °C. That shift changes CaCO3 dissolution and sediment burial.

## Out of scope

- Deleting `uea/carbonate_planktom`, `carbonate_speciation` and `co2_solubility`. When that happens later, `o2_solubility` and `gas_transfer_velocity` in `src/carbonate.F90` must stay, because `uea/oxygen_planktom` uses them.
- A Revelle factor diagnostic, absolute salinity input, and choosing the constants at run time.
