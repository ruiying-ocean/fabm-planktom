import scipy.integrate
import matplotlib.pyplot as plt
import pyfabm

plt.style.use("ggplot")

model = pyfabm.Model("./fabm_0d.yaml")

model.cell_thickness = 10.0
model.dependencies["depth"].value = 5.0
model.dependencies["latitude"].value = 50.0

model.dependencies["temperature"].value = 14.0
model.dependencies["practical_salinity"].value = 35.0
model.dependencies["downwelling_photosynthetic_radiative_flux"].value = 35.0
model.dependencies["planktom/etot"].value = 35.0
model.dependencies["wind_speed"].value = 5.0
model.dependencies["ice_area_fraction"].value = 0.0
model.dependencies["mole_fraction_of_carbon_dioxide_in_air"].value = 278.0
model.dependencies["surface_air_pressure"].value = 101325.0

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
        "pro", "pte", "mes", "gel", "cru", "bac"]
paths = [v.path for v in model.state_variables]
idx = [paths.index(f"planktom/{p}") for p in pfts]

fig, ax = plt.subplots(figsize=(10, 6))
ax.plot(result.t / 86400.0, result.y[idx].T)
ax.set_xlabel("days")
ax.set_ylabel("biomass (mol C m-3)")
ax.legend(pfts, fontsize=8, ncol=4)
plt.tight_layout()
fig.savefig("run_0d.png", dpi=150)
plt.show()
