from pathlib import Path

import scipy.integrate
import matplotlib.pyplot as plt
import pyfabm

plt.style.use("ggplot")

model = pyfabm.Model(str(Path(__file__).with_name("fabm_0d.yaml")))

model.cell_thickness = 10.0
environment = {
    "cell_thickness": 10.0,
    "depth": 5.0,
    "latitude": 50.0,
    "temperature": 14.0,
    "practical_salinity": 35.0,
    "downwelling_photosynthetic_radiative_flux": 35.0,
    "wind_speed": 5.0,
    "ice_area_fraction": 0.0,
    "mole_fraction_of_carbon_dioxide_in_air": 278.0,
    "surface_air_pressure": 101325.0,
    "pressure": 0.0,
    "density": 1025.0,
    "maximum_time_step": 7200.0,
}
for name, value in environment.items():
    if name in model.dependencies:
        model.dependencies[name].value = value
for name in ("dia", "mix", "coc", "pic", "pha", "fix"):
    if f"{name}/par" in model.dependencies:
        model.dependencies[f"{name}/par"].value = 35.0

assert model.start(), "Unmet dependencies"


def dy(t, y):
    model.state[:] = y
    return model.getRates()


result = scipy.integrate.solve_ivp(
    dy,
    [0.0, 3 * 365 * 86400.0],
    model.state,
    method="LSODA",
    rtol=1e-6,
    atol=1e-12,
)

pfts = ["dia", "mix", "coc", "pic", "pha", "fix",
        "pro", "pte", "mes", "gel", "cru"]
paths = [v.path for v in model.state_variables]
idx = [paths.index(f"{p}/c") for p in pfts]
idx.append(paths.index("bacteria/bac"))
pfts.append("bac")

fig, ax = plt.subplots(figsize=(10, 6))
ax.plot(result.t / 86400.0, result.y[idx].T)
ax.set_xlabel("days")
ax.set_ylabel("biomass (mol C m-3)")
ax.legend(pfts, fontsize=8, ncol=4)
plt.tight_layout()
fig.savefig("run_0d.png", dpi=150)
plt.show()
