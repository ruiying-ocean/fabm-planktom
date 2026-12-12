#!/usr/bin/env python3
"""Dependency-light regression checks for FABM-PlankTOM."""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import logging
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pyfabm
import yaml


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

from positivity_limiter import positivity_preserving_timestep


REFERENCE = ROOT / "tests/data/fabm_0d_30d.npz"
COUPLINGS = ROOT / "tests/data/couplings.yaml"
NAMELIST = ROOT / "namelist.trc.sms"
CONFIGS = (
    ROOT / "testcases/fabm.yaml",
    ROOT / "testcases/fabm_tmm.yaml",
    ROOT / "testcases/fabm_tmm_uvic.yaml",
    ROOT / "testcases/fabm_tmm_tom6_legacy.yaml",
    ROOT / "testcases/fabm_0d.yaml",
    ROOT / "testcases/0d_conservation/fabm.yaml",
)
PHYTOPLANKTON = ("dia", "mix", "coc", "pic", "pha", "fix")
ZOOPLANKTON = ("pro", "pte", "mes", "gel", "cru")
FOODS = (
    "poc", "goc", "hoc", "bac", "pro", "pte", "mes", "gel", "cru",
    "dia", "mix", "coc", "pic", "pha", "fix",
)
ENVIRONMENT = {
    "cell_thickness": 10.0,
    "depth": 5.0,
    "latitude": 50.0,
    "temperature": 14.0,
    "practical_salinity": 35.0,
    "downwelling_photosynthetic_radiative_flux": 35.0,
    "wind_speed": 0.0,
    "ice_area_fraction": 0.0,
    "mole_fraction_of_carbon_dioxide_in_air": 278.0,
    "surface_air_pressure": 101325.0,
    "pressure": 0.0,
    "density": 1025.0,
    "maximum_time_step": 7200.0,
    "iron/iron_deposition_flux": 0.0,
}
CARBONATE_FORCING = {
    "wind_speed": 0.0,
    "ice_area_fraction": 0.0,
    "mole_fraction_of_carbon_dioxide_in_air": 280.0,
    "surface_air_pressure": 101325.0,
}
# Reference values from PyCO2SYS 1.8.3.4 with opt_k_carbonic=14 (Millero 2010),
# opt_total_borate=2 (Lee 2010), opt_k_fluoride=1 (Dickson and Riley 1979) and
# opt_k_bisulfate=1 on the total pH scale. mol L-1 is converted with the EOS-80
# in-situ density of seawater 3.3.5. mocsy 2.4.1 alone agrees to 1e-6 in pH and
# 0.03 % in omega, the omega offset coming from the default calcium.
CARBONATE_REFERENCE = {
    "surface": (
        {"temperature": 14.0, "practical_salinity": 35.0, "pressure": 0.0},
        {"tal/tal": 2.30e-3, "dic/c": 2.10e-3, "sil/si": 1.0e-5, "po4/p": 1.0e-6},
        {"pH": 8.010839, "co3": 1.422075e-04, "omega_cal": 3.301962, "omega_ara": 2.116082},
    ),
    "deep": (
        {"temperature": 2.0, "practical_salinity": 34.7, "pressure": 4000.0},
        {"tal/tal": 2.35e-3, "dic/c": 2.25e-3, "sil/si": 1.2e-4, "po4/p": 2.5e-6},
        {"pH": 7.767061, "co3": 7.484106e-05, "omega_cal": 0.773960, "omega_ara": 0.511337},
    ),
}

pyfabm.logger = logging.getLogger("pyfabm")


def parse_parameter_vector(value: str) -> list[float]:
    values = [float(token) for token in value.split(",")]
    if len(values) != len(FOODS):
        raise AssertionError(f"expected {len(FOODS)} comma-separated values, got {len(values)}")
    return values


def find_library(explicit: Path | None) -> Path:
    if explicit is not None:
        return explicit.resolve()
    configured = os.environ.get("FABM_PLANKTOM_LIBRARY")
    if configured:
        return Path(configured).resolve()
    candidates = sorted((ROOT / "build-pyfabm/lib").glob("libfabm_0d_uea.*"))
    if not candidates:
        raise SystemExit("FABM library not found; pass --library or set FABM_PLANKTOM_LIBRARY")
    return candidates[0].resolve()


def configure(model: pyfabm.Model, *, maximum_time_step: float = 7200.0) -> None:
    model.cell_thickness = ENVIRONMENT["cell_thickness"]
    for name, value in ENVIRONMENT.items():
        if name in model.dependencies:
            model.dependencies[name].value = maximum_time_step if name == "maximum_time_step" else value
    for name in PHYTOPLANKTON:
        dependency = f"{name}/par"
        if dependency in model.dependencies:
            model.dependencies[dependency].value = 35.0
    if not model.start():
        raise AssertionError("FABM model has unmet dependencies")


def integrate(model: pyfabm.Model, *, days: int = 30, dt: float = 300.0, inventories: bool = False):
    steps = int(days * 86400 / dt)
    stride = int(3600 / dt)
    state = model.state.copy()
    history = np.empty((steps // stride + 1, state.size))
    totals = (
        np.empty((history.shape[0], len(model.conserved_quantities)))
        if inventories
        else None
    )
    history[0] = state
    if totals is not None:
        model.getRates(0.0)
        totals[0] = model.get_conserved_quantities()

    def rates(time, values):
        model.state[:] = values
        return model.getRates(time)

    record = 1
    for step in range(steps):
        time = step * dt
        k1 = rates(time, state)
        k2 = rates(time + 0.5 * dt, state + 0.5 * dt * k1)
        k3 = rates(time + 0.5 * dt, state + 0.5 * dt * k2)
        k4 = rates(time + dt, state + dt * k3)
        state += dt * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
        if (step + 1) % stride == 0:
            if not np.isfinite(state).all():
                raise AssertionError(f"non-finite state after {(step + 1) * dt / 86400:g} days")
            history[record] = state
            if totals is not None:
                model.state[:] = state
                model.getRates((step + 1) * dt)
                totals[record] = model.get_conserved_quantities()
            record += 1
    return history, totals


def integrate_positive_euler(
    model: pyfabm.Model, *, days: int = 30, timestep: float = 7200.0
) -> tuple[int, int]:
    outer_steps = int(days * 86400 / timestep)
    substeps = 0
    limited_steps = 0
    for outer_step in range(outer_steps):
        remaining = timestep
        limited = False
        outer_substeps = 0
        while remaining > timestep * 1.0e-13:
            time = outer_step * timestep + timestep - remaining
            rates = model.getRates(time)
            substep = positivity_preserving_timestep(
                remaining, (("interior", model.state, rates, None),)
            )
            limited = limited or substep < remaining
            model.state += substep * rates
            if np.any(model.state < 0.0):
                variable = model.state_variables[int(np.argmin(model.state))].path
                raise AssertionError(f"{variable} became negative despite the limiter")
            remaining -= substep
            substeps += 1
            outer_substeps += 1
            if outer_substeps > 1000:
                raise AssertionError("positivity limiter failed to make progress")
        limited_steps += int(limited)
    return substeps, limited_steps


def semantic_hash(path: Path) -> str:
    with path.open() as stream:
        data = yaml.safe_load(stream)
    for instance in ZOOPLANKTON:
        parameters = data["instances"][instance]["parameters"]
        if "rn_prfzoo" not in parameters:
            continue
        preferences = parse_parameter_vector(parameters.pop("rn_prfzoo"))
        biomass = parse_parameter_vector(parameters.pop("rn_bmspft"))
        parameters.update({f"xpref_{food}": value for food, value in zip(FOODS, preferences)})
        parameters.update({f"bms_{food}": value for food, value in zip(FOODS, biomass)})
    canonical = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(canonical).hexdigest()


def parse_namelist(path: Path) -> dict[str, list[float]]:
    text = "\n".join(line.split("!", 1)[0] for line in path.read_text().splitlines())
    assignment = re.compile(
        r"(?ms)^\s*((?:rn|nn|ln)_[a-z0-9_]+)\s*=\s*(.*?)"
        r"(?=^\s*(?:rn|nn|ln)_[a-z0-9_]+\s*=|^\s*/)",
        re.IGNORECASE,
    )

    def number(token: str) -> float:
        if token.strip().lower() in (".true.", ".false."):
            return float(token.strip().lower() == ".true.")
        return float(token.strip().replace("D", "e").replace("d", "e"))

    return {
        name.lower(): [number(token) for token in values.replace("\n", " ").split(",") if token.strip()]
        for name, values in assignment.findall(text)
    }


def check_namelist_translation() -> None:
    namelist = parse_namelist(NAMELIST)
    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        instances = yaml.safe_load(stream)["instances"]
    checked = 0

    def check(instance: str, parameter: str, expected: float) -> None:
        nonlocal checked
        actual = float(instances[instance]["parameters"][parameter])
        if not np.isclose(actual, expected, rtol=1.0e-12, atol=1.0e-18):
            raise AssertionError(f"{instance}.{parameter}: {actual} != namelist value {expected}")
        checked += 1

    def check_vector(instance: str, parameter: str, expected: list[float]) -> None:
        nonlocal checked
        actual = parse_parameter_vector(instances[instance]["parameters"][parameter])
        if not np.allclose(actual, expected, rtol=1.0e-12, atol=1.0e-18):
            raise AssertionError(f"{instance}.{parameter}: {actual} != namelist values {expected}")
        checked += len(expected)

    phyto = ("dia", "mix", "coc", "pic", "pha", "fix")
    phyto_fields = (
        "rn_mumpft",
        "rn_kmnphy",
        "rn_kmpphy",
        "rn_kmfphy",
        "rn_rhfphy",
        "rn_qmaphy",
        "rn_qmiphy",
        "rn_qopphy",
        "rn_alpphy",
        "rn_thmphy",
        "rn_resphy",
        "rn_docphy",
        "rn_domphy",
    )
    for field in phyto_fields:
        for index, instance in enumerate(phyto):
            expected = namelist[field][index] / 122.0 if field == "rn_kmpphy" else namelist[field][index]
            check(instance, field, expected)
    for index, instance in enumerate(phyto):
        check(instance, "rn_mutpft", namelist["rn_mutpft"][index + 6])
        check(instance, "rn_mudpft", namelist["rn_mudpft"][index + 6])
    for instance, field in (
        ("dia", "rn_bsidia"),
        ("dia", "rn_sildia"),
        ("dia", "rn_ferbsi"),
        ("dia", "rn_silbsi"),
        ("dia", "rn_kmsbsi"),
        ("coc", "rn_coccal"),
        ("coc", "rn_discal"),
        ("fix", "rn_munfix"),
    ):
        check(instance, field, namelist[field][0])

    zoo_fields = ("rn_ggezoo", "rn_sigzoo", "rn_unazoo", "rn_grazoo", "rn_grkzoo", "rn_reszoo", "rn_retzoo")
    for field in zoo_fields:
        for index, instance in enumerate(ZOOPLANKTON):
            check(instance, field, namelist[field][index])
    for zoo_index, instance in enumerate(ZOOPLANKTON):
        check(instance, "nn_morsqu", namelist["nn_morsqu"][0])
        check(instance, "fecal_size_class", namelist["nn_sizzoo"][zoo_index])
        check(instance, "rn_mutpft", namelist["rn_mutpft"][zoo_index + 1])
        check(instance, "rn_mudpft", namelist["rn_mudpft"][zoo_index + 1])
        check(instance, "rn_gramin", namelist["rn_gramin"][0])
        check(instance, "rn_denno3", namelist["rn_denno3"][0])
        check(instance, "rn_coccal", namelist["rn_coccal"][0])
        check(instance, "rn_discal", namelist["rn_discal"][0])
        check_vector(
            instance,
            "rn_prfzoo",
            namelist["rn_prfzoo"][zoo_index::len(ZOOPLANKTON)],
        )
        check_vector(instance, "rn_bmspft", namelist["rn_bmspft"])
    for instance, rate, temperature_factor in (
        ("gel", "rn_morgel", "rn_motgel"),
        ("cru", "rn_morcru", "rn_motcru"),
    ):
        check(instance, "rn_mortor", namelist[rate][0])
        check(instance, "rn_motorc", namelist[temperature_factor][0])
    check("pte", "rn_pteara", namelist["rn_pteara"][0])
    check("pte", "rn_disara", namelist["rn_disara"][0])

    bacteria_fields = (
        "rn_grabac",
        "rn_rembac",
        "rn_kmobac",
        "rn_kmfbac",
        "rn_ggebac",
        "rn_ggtbac",
        "rn_resbac",
        "rn_retbac",
        "rn_gbadoc",
        "rn_gbapoc",
        "rn_gbagoc",
        "rn_gbahoc",
        "rn_gbagon",
        "rn_denno3",
    )
    for field in bacteria_fields:
        check("bacteria", field, namelist[field][0])
    for index, suffix in enumerate(("doc", "poc", "goc", "hoc")):
        check("bacteria", f"rn_bmsdet_{suffix}", namelist["rn_bmsdet"][index])
    check("bacteria", "rn_mutbac", namelist["rn_mutpft"][0])
    check("bacteria", "rn_mudbac", namelist["rn_mudpft"][0])

    for field in ("rn_ag1poc", "rn_ag2poc", "rn_ag3poc", "rn_ag4poc", "rn_ag5doc", "rn_ag6doc", "rn_ag7doc"):
        check("aggregation", field, namelist[field][0])
    for field in (
        "rn_sedfer", "rn_scofer", "rn_scmfer", "rn_ligfrn", "rn_ligfrs", "rn_ligdpn", "rn_ligdps", "rn_liglat",
        "rn_ligmin", "rn_scaveff",
    ):
        check("iron", field, namelist[field][0])
    # no switch in the port: bacteria always return respired and surplus iron
    if not namelist["ln_bacfer"][0]:
        raise AssertionError("ln_bacfer must be .true.: the port always closes the iron budget of bacteria")
    for field in ("rn_lyoco3", "rn_lyscal", "rn_lysara"):
        check("caco3_dissolution", field, namelist[field][0])
    check("silica_dissolution", "rn_remdsi", namelist["rn_remdsi"][0])
    check("sediment", "rn_kmobac", namelist["rn_kmobac"][0])
    check("sediment", "rn_remdsi", namelist["rn_remdsi"][0])
    check("pom_small", "ws", namelist["rn_snkpoc"][0])
    check("pom_huge", "ws", namelist["rn_snkhoc"][0])
    check("pom_large", "ws", namelist["rn_snkpoc"][0])  # NEMO's lower limit, dnsmin
    for field in ("rn_sisgoc", "rn_siegoc", "rn_snkmax"):
        check("pom_large", field, namelist[field][0])
    print(f"PASS {checked} namelist-derived bindings match the canonical FABM translation")


def check_generated_configs() -> None:
    subprocess.run(
        [sys.executable, str(ROOT / "tools/generate_configs.py"), "--check"],
        cwd=ROOT,
        check=True,
    )
    print("PASS generated configurations are current")


def check_configs(library: Path) -> None:
    for path in CONFIGS:
        model = pyfabm.Model(str(path), libname=str(library))
        paths = [variable.path for variable in model.state_variables]
        if len(paths) != 53 or any(path.startswith("planktom/") for path in paths):
            raise AssertionError(f"{path}: expected 53 coordinator-free states")
    print(f"PASS {len(CONFIGS)} canonical configurations load with 53 states")


def check_couplings(library: Path) -> None:
    """The models' default couplings equal the pinned wiring; a configuration can override them."""
    with COUPLINGS.open() as stream:
        pinned = yaml.safe_load(stream)
    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        config = yaml.safe_load(stream)
    # optional instances, so that their defaults are covered too
    config["instances"].update(
        optics={"model": "uea/planktom_optics"}, dust={"model": "uea/dust"}, river={"model": "uea/river"}
    )

    def targets(couplings: dict) -> dict:
        instances = copy.deepcopy(config["instances"])
        for name, coupling in couplings.items():
            instances[name]["coupling"] = {**(instances[name].get("coupling") or {}), **coupling}
        model = pyfabm.Model({"instances": instances}, libname=str(library))
        return {coupling.name: coupling.value for coupling in model.couplings}

    default, spelled_out = targets({}), targets(pinned)
    wrong = [
        f"{name}/{dependency}"
        for name, coupling in pinned.items()
        for dependency in coupling
        if default[f"{name}/{dependency}"] != spelled_out[f"{name}/{dependency}"]
    ]
    if wrong:
        raise AssertionError(f"default couplings differ from {COUPLINGS.relative_to(ROOT)}: {wrong}")
    rewired = targets({"pro": {"fec_c": "pom_large/c"}})
    if rewired["pro/fec_c"] != spelled_out["mes/fec_c"]:
        raise AssertionError("a coupling in the configuration does not override the model default")
    print(f"PASS {sum(map(len, pinned.values()))} default couplings match the pinned wiring")


def check_grazing_vector_validation(library: Path) -> None:
    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        config = yaml.safe_load(stream)
    config["instances"]["pro"]["parameters"]["rn_prfzoo"] = "0.1,0.2"
    try:
        pyfabm.Model(config, libname=str(library))
    except pyfabm.FABMException as error:
        if "rn_prfzoo must contain exactly 15" not in str(error):
            raise
    else:
        raise AssertionError("malformed grazing vector was accepted")
    print("PASS malformed grazing vectors are rejected")


def check_bgcnul(library: Path) -> None:
    config_path = ROOT / "testcases/0d_conservation/fabm.yaml"
    with config_path.open() as stream:
        limited_config = yaml.safe_load(stream)
    # Make the otherwise very slow quadratic carbonate dissolution observable
    # in a focused two-day limiter stress without changing canonical science.
    limited_config["instances"]["caco3_dissolution"]["parameters"].update(
        {"rn_lyoco3": 1.0, "rn_lyscal": 10.0, "rn_lysara": 10.0}
    )
    # Isolate particle donor checks from Fe resupplied by scavenging.
    limited_config["instances"]["iron"]["parameters"]["rn_scofer"] = 0.0
    limited = pyfabm.Model(limited_config, libname=str(library))
    scale_names = (
        "po4", "din", "fe", "sil", "bsi",
        *(f"phy_{name}" for name in PHYTOPLANKTON),
        *(f"zoo_{name}" for name in ZOOPLANKTON),
        "doc", "bac", "poc", "goc", "hoc",
        "gon", "sfe", "bfe", "ufe", "dsi", "cal", "ara",
    )
    scale_variables = {
        name: limited.findDiagnosticVariable(f"bgcnul/scale_{name}")
        for name in scale_names
    }
    for variable in scale_variables.values():
        variable.save = True

    raw_config = copy.deepcopy(limited_config)
    raw_config["instances"].pop("bgcnul")
    for name in ("pom_small", "pom_large", "pom_huge"):
        coupling = raw_config["instances"][name]["coupling"]
        for dependency in [key for key in coupling if key.startswith("local_")]:
            coupling.pop(dependency)
    raw = pyfabm.Model(raw_config, libname=str(library))

    configure(limited)
    configure(raw)
    paths = [variable.path for variable in limited.state_variables]
    if set(paths) != {variable.path for variable in raw.state_variables}:
        raise AssertionError("bgcnul changed the state-variable set")
    initial = {variable.path: float(variable.value) for variable in limited.state_variables}
    dt_seconds = ENVIRONMENT["maximum_time_step"]

    def assign(model: pyfabm.Model, values: dict[str, float]) -> None:
        for variable in model.state_variables:
            variable.value = values[variable.path]

    def aligned_rates(model: pyfabm.Model) -> np.ndarray:
        by_path = dict(
            zip(
                (variable.path for variable in model.state_variables),
                model.getRates(0.0),
            )
        )
        return np.array([by_path[path] for path in paths])

    def evaluate(
        values: dict[str, float],
    ) -> tuple[np.ndarray, np.ndarray, dict[str, float]]:
        assign(limited, values)
        assign(raw, values)
        limited_rates = aligned_rates(limited)
        raw_rates = aligned_rates(raw)
        scales = {name: float(variable.value) for name, variable in scale_variables.items()}
        outside = {name: value for name, value in scales.items() if not 0.0 <= value <= 1.0}
        if outside:
            raise AssertionError(f"unbounded bgcnul scales: {outside}")
        return limited_rates, raw_rates, scales

    index = {path: position for position, path in enumerate(paths)}

    def assert_floors(
        label: str,
        values: dict[str, float],
        rates: np.ndarray,
        protected: tuple[tuple[str, float], ...],
    ) -> None:
        for path, floor in protected:
            updated = values[path] + dt_seconds * rates[index[path]]
            tolerance = max(1.0e-24, max(floor, abs(values[path])) * 1.0e-10)
            if updated < floor - tolerance:
                raise AssertionError(
                    f"{label}: bgcnul permits {path}={updated:.3e} below {floor:.3e}"
                )

    def assert_correction_conservation(
        label: str,
        values: dict[str, float],
        limited_rates: np.ndarray,
        raw_rates: np.ndarray,
        *,
        exclude_nitrogen: bool = False,
    ) -> None:
        assign(limited, values)
        limited.getRates(0.0)
        before = limited.get_conserved_quantities().copy()
        correction = limited_rates - raw_rates
        assign(
            limited,
            {
                path: value + correction[index[path]]
                for path, value in values.items()
            },
        )
        limited.getRates(0.0)
        after = limited.get_conserved_quantities()
        errors = dict(
            zip(
                (quantity.name for quantity in limited.conserved_quantities),
                after - before,
            )
        )
        names = [
            "total_carbon", "total_nitrogen", "total_phosphorus",
            "total_iron", "total_silicate",
        ]
        if exclude_nitrogen:
            names.remove("total_nitrogen")
        for name in names:
            if abs(errors[name]) > 1.0e-10:
                raise AssertionError(
                    f"{label}: bgcnul correction changes {name} by {errors[name]:.3e}"
                )

    def run_stress(
        label: str,
        values: dict[str, float],
        selected_scale: str,
        protected: tuple[tuple[str, float], ...],
    ) -> float:
        limited_rates, raw_rates, scales = evaluate(values)
        if scales[selected_scale] >= 1.0 - 1.0e-12:
            raise AssertionError(
                f"{label}: scale_{selected_scale} did not activate ({scales[selected_scale]:.6g})"
            )
        assert_floors(label, values, limited_rates, protected)
        assert_correction_conservation(label, values, limited_rates, raw_rates)
        return scales[selected_scale]

    abundant = initial.copy()
    abundant.update(
        {"din/n": 1.0e-2, "po4/p": 1.0e-3, "fer/fe": 1.0e-5, "sil/si": 1.0e-3}
    )
    limited_rates, raw_rates, abundant_scales = evaluate(abundant)
    active = {
        name: value
        for name, value in abundant_scales.items()
        if abs(value - 1.0) > 1.0e-14
    }
    if active:
        raise AssertionError(f"bgcnul active with abundant resources: {active}")
    if not np.allclose(limited_rates, raw_rates, rtol=1.0e-12, atol=1.0e-20):
        difference = np.abs(limited_rates - raw_rates)
        worst = int(np.argmax(difference))
        raise AssertionError(
            f"inactive bgcnul changed {paths[worst]} by {difference[worst]:.3e}"
        )

    depleted = abundant.copy()
    for path in depleted:
        if path.split("/", 1)[0] in PHYTOPLANKTON:
            depleted[path] = initial[path] * 1.0e4
    depleted.update({"din/n": 1.0e-6, "po4/p": 1.0e-7, "fer/fe": 1.0e-9})
    limited_rates, raw_rates, depleted_scales = evaluate(depleted)
    for name in ("po4", "din", "fe"):
        if depleted_scales[name] >= 1.0:
            raise AssertionError(
                f"depleted case did not activate scale_{name}: {depleted_scales[name]:.6g}"
            )
    assert_floors(
        "depleted nutrients",
        depleted,
        limited_rates,
        (
            ("din/n", 1.0e-10),
            ("po4/p", 1.0e-10 / 122.0),
            ("fer/fe", 1.0e-13),
        ),
    )
    # Diazotroph growth includes an external N2-fixation source in this case.
    assert_correction_conservation(
        "depleted nutrients",
        depleted,
        limited_rates,
        raw_rates,
        exclude_nitrogen=True,
    )

    isolated = initial.copy()
    organic_instances = PHYTOPLANKTON + ZOOPLANKTON + (
        "doc", "pom_small", "pom_large", "pom_huge", "bacteria",
    )
    for path in isolated:
        if path.split("/", 1)[0] in organic_instances:
            isolated[path] = 0.0
    isolated.update(
        {
            "din/n": 1.0e-2,
            "po4/p": 1.0e-3,
            "fer/fe": 1.0e-5,
            "sil/si": 1.0e-3,
            "oxy/oxy": 2.0e-4,
        }
    )

    silicate = isolated.copy()
    silicate.update(
        {
            "sil/si": 2.0e-6,
            "dia/c": 1.0e-2,
            "dia/fe": 8.6e-8,
            "dia/ch": 6.0e-3,
            "dia/si": 0.0,
        }
    )
    stress_scales = {
        "Si": run_stress("dissolved silicate", silicate, "sil", (("sil/si", 1.0e-10),))
    }

    phytoplankton = isolated.copy()
    phytoplankton.update(
        {"mix/c": 1.0e-8, "mix/fe": 8.6e-14, "mix/ch": 4.5e-9, "mes/c": 1.0e-3}
    )
    stress_scales["phy_mix"] = run_stress(
        "phytoplankton donor",
        phytoplankton,
        "phy_mix",
        (("mix/c", 0.0), ("mix/fe", 0.0), ("mix/ch", 0.0)),
    )

    pro = isolated.copy()
    pro.update({"pro/c": 1.0e-8, "mes/c": 1.0e-3})
    stress_scales["zoo_pro"] = run_stress(
        "zooplankton donor", pro, "zoo_pro", (("pro/c", 1.0e-10),)
    )

    doc = isolated.copy()
    doc.update({"doc/c": 1.0e-8, "pom_large/c": 1.0e-2})
    stress_scales["DOC"] = run_stress("DOC donor", doc, "doc", (("doc/c", 1.0e-10),))

    bacteria = isolated.copy()
    bacteria.update({"bacteria/bac": 1.0e-8, "mes/c": 1.0e-3})
    stress_scales["BAC"] = run_stress(
        "bacterial donor", bacteria, "bac", (("bacteria/bac", 1.0e-10),)
    )

    # BAC grazing is food for pro, so the bacterial mask must be included in
    # the same fixed point as the pro donor check. A sequential pass leaves pro
    # just below its floor after its previously counted growth is reduced.
    coupled = isolated.copy()
    coupled.update({"pro/c": 4.0e-10, "bacteria/bac": 1.0e-8, "mes/c": 1.0e-3})
    limited_rates, raw_rates, coupled_scales = evaluate(coupled)
    if coupled_scales["zoo_pro"] >= 1.0 or coupled_scales["bac"] >= 1.0:
        raise AssertionError(f"coupled zoo/BAC case did not activate both scales: {coupled_scales}")
    assert_floors(
        "coupled zoo/BAC donors",
        coupled,
        limited_rates,
        (("pro/c", 1.0e-10), ("bacteria/bac", 1.0e-10)),
    )
    assert_correction_conservation(
        "coupled zoo/BAC donors", coupled, limited_rates, raw_rates
    )

    # Particle reaction masks use the maximum host step just like bgcnul in
    # NEMO. A six-hour stress step activates all three class checks while
    # abundant dissolved resources keep this test focused on particulate C.
    dt_seconds = 21600.0
    for model in (limited, raw):
        model.dependencies["maximum_time_step"].value = dt_seconds

    particle = isolated.copy()
    particle.update({"pom_small/c": 1.0e-8, "mes/c": 1.0e-3})
    stress_scales["POC"] = run_stress(
        "small-particle donor", particle, "poc", (("pom_small/c", 0.0),)
    )

    particle = isolated.copy()
    particle.update({"pom_large/c": 1.0e-8, "mes/c": 1.0e-3})
    stress_scales["GOC"] = run_stress(
        "large-particle donor", particle, "goc", (("pom_large/c", 0.0),)
    )

    particle = isolated.copy()
    particle.update({"pom_huge/c": 1.0e-8, "mes/c": 1.0e-3})
    stress_scales["HOC"] = run_stress(
        "huge-particle donor", particle, "hoc", (("pom_huge/c", 1.0e-10),)
    )

    particle = isolated.copy()
    particle.update(
        {"pom_large/c": 1.0e-2, "pom_large/n": 1.0e-12,
         "pom_large/fe": 1.0e-4, "mes/c": 1.0e-3}
    )
    stress_scales["GON"] = run_stress(
        "large-particle nitrogen donor", particle, "gon", (("pom_large/n", 0.0),)
    )

    particle = isolated.copy()
    particle.update(
        {"pom_small/c": 1.0e-2, "pom_small/fe": 1.0e-16,
         "fer/fe": 1.0e-13, "bacteria/bac": 1.0e-3, "doc/c": 1.0e-2}
    )
    stress_scales["SFE"] = run_stress(
        "small-particle iron donor", particle, "sfe",
        (("pom_small/fe", 0.0), ("fer/fe", 1.0e-13)),
    )

    particle = isolated.copy()
    particle.update(
        {"pom_large/c": 1.0e-2, "pom_large/n": 1.0e-2,
         "pom_large/fe": 1.0e-16, "fer/fe": 1.0e-13,
         "bacteria/bac": 1.0e-2, "doc/c": 1.0e-2}
    )
    stress_scales["BFE"] = run_stress(
        "large-particle iron donor", particle, "bfe",
        (("pom_large/fe", 0.0), ("fer/fe", 1.0e-13)),
    )

    particle = isolated.copy()
    particle.update(
        {"pom_huge/c": 1.0e-2, "pom_huge/fe": 2.0e-15,
         "fer/fe": 1.0e-13, "bacteria/bac": 1.0e-2, "doc/c": 1.0e-2}
    )
    stress_scales["UFE"] = run_stress(
        "huge-particle iron donor", particle, "ufe",
        (("pom_huge/fe", 1.0e-15), ("fer/fe", 1.0e-13)),
    )

    # PlankTOM c8a5bfd: Fe-rich particles must not release dissolved Fe
    # from remineralisation that the particulate donor check has removed.
    iron_index = next(
        i for i, quantity in enumerate(limited.conserved_quantities)
        if quantity.name == "total_iron"
    )
    for instance, scale, floor in (
        ("pom_small", "sfe", 0.0),
        ("pom_large", "bfe", 0.0),
        ("pom_huge", "ufe", 1.0e-15),
    ):
        particle = isolated.copy()
        particle.update(
            {f"{instance}/c": 1.0e-8, f"{instance}/fe": 1.0e-9,
             "fer/fe": 1.0e-8, "bacteria/bac": 1.0e-3}
        )
        label = f"Fe-rich {instance} remineralisation"
        limited_rates, raw_rates, scales = evaluate(particle)
        if scales[scale] >= 1.0 or raw_rates[index["fer/fe"]] <= 0.0:
            raise AssertionError(f"{label}: positive Fe regeneration was not clipped")
        assert_floors(
            label, particle, limited_rates,
            ((f"{instance}/fe", floor), ("fer/fe", 1.0e-13)),
        )
        before = limited.get_conserved_quantities()[iron_index]
        assign(limited, {
            path: value + dt_seconds * limited_rates[index[path]]
            for path, value in particle.items()
        })
        limited.getRates(dt_seconds)
        after = limited.get_conserved_quantities()[iron_index]
        if not np.isclose(after, before, rtol=1.0e-12, atol=1.0e-18):
            raise AssertionError(f"{label}: total Fe changed by {after - before:.3e}")

    particle = isolated.copy()
    particle.update({"pom_large/si": 1.01e-10, "sil/si": 1.0e-10})
    stress_scales["DSI"] = run_stress(
        "detrital-silica donor", particle, "dsi", (("pom_large/si", 1.0e-10),)
    )

    dt_seconds = 172800.0
    for model in (limited, raw):
        model.dependencies["maximum_time_step"].value = dt_seconds
    particle = isolated.copy()
    particle.update({"pom_large/cal": 1.0e-8, "dic/c": 1.0e-3, "tal/tal": 0.0})
    stress_scales["CAL"] = run_stress(
        "calcite donor", particle, "cal", (("pom_large/cal", 0.0),)
    )
    particle = isolated.copy()
    particle.update({"pom_large/ara": 1.0e-8, "dic/c": 1.0e-3, "tal/tal": 0.0})
    stress_scales["ARA"] = run_stress(
        "aragonite donor", particle, "ara", (("pom_large/ara", 0.0),)
    )

    dt_seconds = ENVIRONMENT["maximum_time_step"]
    for model in (limited, raw):
        model.dependencies["maximum_time_step"].value = dt_seconds

    print(
        "PASS joint bgcnul limiter and Fe-rich remineralisation "
        f"(P={depleted_scales['po4']:.3g}, N={depleted_scales['din']:.3g}, "
        f"Fe={depleted_scales['fe']:.3g}; "
        + ", ".join(f"{name}={value:.3g}" for name, value in stress_scales.items())
        + ")"
    )


def check_pom_column_limiter(library: Path) -> None:
    transported = (
        ("POC", "pom_small/c", "sediment/sed_poc", 0.0, 1.0e-8),
        ("GOC", "pom_large/c", "sediment/sed_goc", 0.0, 1.0e-8),
        ("HOC", "pom_huge/c", "sediment/sed_hoc", 1.0e-10, 1.0e-8),
        ("GON", "pom_large/n", "sediment/sed_gon", 0.0, 1.0e-9),
        ("SFE", "pom_small/fe", "sediment/sed_sfe", 0.0, 1.0e-12),
        ("BFE", "pom_large/fe", "sediment/sed_bfe", 0.0, 1.0e-12),
        ("UFE", "pom_huge/fe", "sediment/sed_ufe", 1.0e-15, 1.0e-13),
        ("DSI", "pom_large/si", "sediment/sed_dsi", 1.0e-10, 1.7e-10),
        ("CAL", "pom_large/cal", "sediment/sed_cal", 0.0, 1.0e-8),
        ("ARA", "pom_large/ara", "sediment/sed_ara", 0.0, 1.0e-8),
    )

    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        sink_config = yaml.safe_load(stream)
    for name in ("rn_grabac", "rn_remdsi", "rn_lyscal", "rn_lysara"):
        sink_config["instances"]["sediment"]["parameters"][name] = 0.0
    still_config = copy.deepcopy(sink_config)
    for name in ("pom_small", "pom_large", "pom_huge"):
        still_config["instances"][name]["parameters"]["ws"] = 0.0
    for name in ("rn_sisgoc", "rn_siegoc", "rn_snkmax"):
        del still_config["instances"]["pom_large"]["parameters"][name]

    sink = pyfabm.Model(sink_config, libname=str(library))
    still = pyfabm.Model(still_config, libname=str(library))
    carbon = {"POC": "pom_small", "GOC": "pom_large", "HOC": "pom_huge"}
    flux_diagnostics = {
        label: [sink.findDiagnosticVariable(f"{name}/{flux}") for flux in ("c_flux", "bottom_c_flux")]
        for label, name in carbon.items()
    }
    for pair in flux_diagnostics.values():
        for variable in pair:
            variable.save = True
    configure(sink)
    configure(still)
    paths = [variable.path for variable in sink.state_variables]
    values = {variable.path: float(variable.value) for variable in sink.state_variables}
    organic = PHYTOPLANKTON + ZOOPLANKTON + (
        "doc", "pom_small", "pom_large", "pom_huge", "bacteria", "sediment",
    )
    for path in values:
        if path.split("/", 1)[0] in organic:
            values[path] = 0.0
    values.update(
        {
            "din/n": 1.0e-2,
            "po4/p": 1.0e-3,
            "fer/fe": 1.0e-13,
            "sil/si": 1.0e-3,
            "oxy/oxy": 2.0e-4,
            **{water_path: initial for _, water_path, _, _, initial in transported},
        }
    )

    rates = []
    for model in (sink, still):
        for variable in model.state_variables:
            variable.value = values[variable.path]
        by_path = dict(
            zip((variable.path for variable in model.state_variables), model.getRates(0.0))
        )
        rates.append(by_path)

    dt = ENVIRONMENT["maximum_time_step"]
    bottom_fluxes = {}
    for label, water_path, sediment_path, floor, _ in transported:
        updated = values[water_path] + dt * rates[0][water_path]
        tolerance = max(1.0e-24, max(floor, values[water_path]) * 1.0e-10)
        if updated < floor - tolerance:
            raise AssertionError(
                f"combined {label} biology+sinking reaches {updated:.3e} below {floor:.3e}"
            )

        water_loss = -(rates[0][water_path] - rates[1][water_path])
        sediment_gain = rates[0][sediment_path] - rates[1][sediment_path]
        expected_gain = water_loss * ENVIRONMENT["cell_thickness"] * 1000.0
        if water_loss <= 0.0 or not np.isclose(
            sediment_gain, expected_gain, rtol=1.0e-13, atol=1.0e-24
        ):
            raise AssertionError(
                f"limited bottom {label} flux is not paired: "
                f"water={expected_gain:.3e}, sediment={sediment_gain:.3e}"
            )
        bottom_fluxes[label] = sediment_gain

    # in one cell the lower face is the bed, so the export profile equals the deposition
    for label, pair in flux_diagnostics.items():
        c_flux, bottom_c_flux = (float(variable.value) for variable in pair)
        if not np.allclose([c_flux, bottom_c_flux], bottom_fluxes[label], rtol=1.0e-13, atol=1.0e-30):
            raise AssertionError(
                f"{carbon[label]}/c_flux {c_flux:.6e} and bottom_c_flux {bottom_c_flux:.6e} "
                f"differ from the deposited {label} flux {bottom_fluxes[label]:.6e}"
            )

    print(
        "PASS all particle elements preserve floors and exact bottom pairing, and c_flux matches it "
        + "(" + ", ".join(f"{name}={flux:.3e}" for name, flux in bottom_fluxes.items()) + ")"
    )


def check_implicit_sinking(library: Path) -> None:
    """Backward Euler: each particle leaves at its speed times the concentration at the end of the step.

    The large particle and everything it carries sink at NEMO's density-dependent speed (bgcsnk.F90:74-105),
    the small and the huge one at a constant speed.
    """
    pools = {
        "pom_small": {"c": "poc", "fe": "sfe"},
        "pom_large": {"c": "goc", "n": "gon", "fe": "bfe", "cal": "cal", "ara": "ara", "si": "dsi"},
        "pom_huge": {"c": "hoc", "fe": "ufe"},
    }
    # (GOC, calcite, aragonite, opal) in mol L-1, degC and speed in m d-1 from NEMO's formula with rn_sisgoc 0.0303,
    # rn_siegoc 0.6923, rn_snkpoc 10, rn_snkmax 150 and the UNESCO EOS-80 check values 1027.67547 (5 degC) and
    # 1023.34306 kg m-3 (25 degC) at S 35 and the surface
    cases = {
        "organic": ((1.0e-7, 0.0, 0.0, 0.0), 5.0, 56.001845),
        "warm organic": ((1.0e-7, 0.0, 0.0, 0.0), 25.0, 59.172478),
        "ballasted": ((1.0e-7, 2.0e-8, 1.0e-8, 5.0e-8), 5.0, 78.171671),
        "calcite": ((1.0e-9, 1.0e-7, 0.0, 0.0), 5.0, 150.0),
        "trace": ((1.0e-19, 0.0, 0.0, 0.0), 5.0, 10.0),
    }
    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        config = yaml.safe_load(stream)
    for name in ("rn_grabac", "rn_remdsi", "rn_lyscal", "rn_lysara"):
        config["instances"]["sediment"]["parameters"][name] = 0.0
    for label, ((goc, cal, ara, si), temperature, large_speed) in cases.items():
        speeds = {"pom_small": 10.0, "pom_large": large_speed, "pom_huge": 150.0}
        concentrations = {
            "pom_small": {"c": 1.0e-7, "fe": 2.0e-13},
            "pom_large": {"c": goc, "n": goc * 16.0 / 122.0, "fe": goc * 2.0e-6, "cal": cal, "ara": ara, "si": si},
            "pom_huge": {"c": 1.0e-7, "fe": 2.0e-13},
        }
        # at 28800 s, 150 m d-1 crosses five 10 m cells in a step
        for dt in (60.0, 28800.0):
            model = pyfabm.Model(config, libname=str(library))
            configure(model, maximum_time_step=dt)
            model.dependencies["temperature"].value = temperature
            for variable in model.state_variables:
                instance, name = variable.path.split("/", 1)
                if instance in PHYTOPLANKTON + ZOOPLANKTON + ("doc", "bacteria", "sediment"):
                    variable.value = 0.0
                elif instance in pools:
                    variable.value = concentrations[instance][name]
            rates = dict(zip((variable.path for variable in model.state_variables), model.getRates(0.0)))
            for instance, elements in pools.items():
                for element, pool in elements.items():
                    start = concentrations[instance][element]
                    if start == 0.0:
                        continue
                    end = start + dt * rates[f"{instance}/{element}"]
                    found = rates[f"sediment/sed_{pool}"] / (1000.0 * end) * 86400.0
                    if not np.isclose(found, speeds[instance], rtol=1.0e-5):
                        raise AssertionError(
                            f"{label}, {dt:g} s: {pool} leaves at {found:.4f} m d-1 times its end-of-step "
                            f"concentration, expected {speeds[instance]:.4f}"
                        )
    print("PASS particles sink implicitly, the large one with its load at NEMO's ballasted speed (10 to 150 m d-1)")


def run_reference(library: Path):
    config = ROOT / "testcases/fabm_0d.yaml"
    model = pyfabm.Model(str(config), libname=str(library))
    configure(model, maximum_time_step=300.0)  # the step that integrate takes
    history, _ = integrate(model)
    return model, history


def update_reference(library: Path) -> None:
    model, history = run_reference(library)
    metadata = {
        "format": 1,
        "config_sha256": semantic_hash(ROOT / "testcases/fabm_0d.yaml"),
        "days": 30,
        "dt_seconds": 300.0,
        "snapshot_seconds": 3600.0,
        "environment": ENVIRONMENT,
        "namelist_sha256": hashlib.sha256(NAMELIST.read_bytes()).hexdigest(),
        "provenance": "modular implementation using the repository namelist.trc.sms defaults",
    }
    REFERENCE.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        REFERENCE,
        metadata=json.dumps(metadata, sort_keys=True),
        paths=np.array([variable.path for variable in model.state_variables]),
        times=np.arange(history.shape[0]) * 3600.0,
        history=history,
    )
    print(f"wrote {REFERENCE.relative_to(ROOT)}")


def check_reference(library: Path) -> None:
    if not REFERENCE.exists():
        raise AssertionError(f"missing {REFERENCE}; run with --update-reference")
    reference = np.load(REFERENCE)
    metadata = json.loads(str(reference["metadata"]))
    config_hash = semantic_hash(ROOT / "testcases/fabm_0d.yaml")
    if metadata["config_sha256"] != config_hash:
        raise AssertionError("fabm_0d.yaml changed; review and regenerate the reference")
    namelist_hash = hashlib.sha256(NAMELIST.read_bytes()).hexdigest()
    if metadata["namelist_sha256"] != namelist_hash:
        raise AssertionError("namelist.trc.sms changed; review and regenerate the reference")
    model, actual = run_reference(library)
    paths = np.array([variable.path for variable in model.state_variables])
    if not np.array_equal(paths, reference["paths"]):
        raise AssertionError("state-variable paths differ from the reference")
    expected = reference["history"]
    if not np.allclose(actual, expected, rtol=5.0e-12, atol=5.0e-18):
        difference = np.abs(actual - expected)
        index = np.unravel_index(np.argmax(difference), difference.shape)
        raise AssertionError(
            f"30-day trajectory changed at {paths[index[1]]}: "
            f"max abs difference {difference[index]:.3e}"
        )
    print(f"PASS 30-day trajectory ({actual.shape[0]} hourly snapshots)")


def check_conservation(library: Path) -> None:
    model = pyfabm.Model(str(ROOT / "testcases/0d_conservation/fabm.yaml"), libname=str(library))
    configure(model, maximum_time_step=300.0)
    _, totals = integrate(model, inventories=True)
    names = [quantity.name for quantity in model.conserved_quantities]
    relative = (totals - totals[0]) / np.abs(totals[0])
    maximum = dict(zip(names, np.max(np.abs(relative), axis=0)))
    for name in ("total_carbon", "total_phosphorus", "total_silicate", "total_iron"):
        if maximum[name] > 1.0e-10:
            raise AssertionError(f"{name} drift {maximum[name]:.3e} exceeds 1e-10")
    final = dict(zip(names, relative[-1]))
    # N2 fixation only; with is_n2_fixer off nitrogen holds to ~1e-15
    if not 1.0e-5 < final["total_nitrogen"] < 1.0e-4:
        raise AssertionError(f"unexpected nitrogen drift {final['total_nitrogen']:.3e}")
    print(
        "PASS conservation "
        f"(C={final['total_carbon']:+.2e}, P={final['total_phosphorus']:+.2e}, "
        f"Si={final['total_silicate']:+.2e}, N={final['total_nitrogen']:+.2e}, "
        f"Fe={final['total_iron']:+.2e})"
    )


def check_positivity_limiter(library: Path) -> None:
    state = np.array([1.0, 0.0])
    source = np.array([-2.0, 2.0])
    substep = positivity_preserving_timestep(
        1.0, (("transfer", state, source, None),)
    )
    updated = state + substep * source
    if np.any(updated < 0.0) or not np.isclose(updated.sum(), state.sum()):
        raise AssertionError("positivity limiter does not preserve a paired transfer")

    model = pyfabm.Model(
        str(ROOT / "testcases/fabm_0d.yaml"), libname=str(library)
    )
    configure(model)
    full_substeps, full_limited = integrate_positive_euler(model)

    model = pyfabm.Model(
        str(ROOT / "testcases/0d_conservation/fabm.yaml"), libname=str(library)
    )
    configure(model)
    model.getRates(0.0)
    initial = model.get_conserved_quantities().copy()
    closed_substeps, closed_limited = integrate_positive_euler(model)
    model.getRates(30.0 * 86400.0)
    final = model.get_conserved_quantities()
    relative = (final - initial) / np.abs(initial)
    errors = dict(zip((quantity.name for quantity in model.conserved_quantities), relative))
    for name in ("total_carbon", "total_phosphorus", "total_silicate", "total_iron"):
        if abs(errors[name]) > 1.0e-12:
            raise AssertionError(
                f"positivity-limited Euler {name} drift is {errors[name]:.3e}"
            )

    print(
        "PASS repair-free positivity limiter "
        f"(full: {full_limited} limited steps/{full_substeps} substeps; "
        f"closed: {closed_limited}/{closed_substeps}; "
        f"C={errors['total_carbon']:+.2e}, "
        f"P={errors['total_phosphorus']:+.2e}, "
        f"Si={errors['total_silicate']:+.2e}, Fe={errors['total_iron']:+.2e})"
    )



def check_scavenging_retention(library: Path) -> None:
    """rn_scaveff keeps iron on the particle that scavenged it; calcite and opal ride on GOC."""
    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        config = yaml.safe_load(stream)
    config["instances"]["iron"]["parameters"]["rn_scaveff"] = 0.5
    model = pyfabm.Model(config, libname=str(library))
    fluxes = {
        name: model.findDiagnosticVariable(f"iron/{name}")
        for name in ("xscave", "xscave_to_sfe", "xscave_to_bfe", "xscave_to_ufe")
    }
    for variable in fluxes.values():
        variable.save = True
    configure(model)
    model.getRates(0.0)
    state = {variable.path: float(variable.value) for variable in model.state_variables}
    mineral = state["pom_large/cal"] + state["pom_large/si"]
    particles = {
        "sfe": state["pom_small/c"],
        "bfe": state["pom_large/c"] + mineral,
        "ufe": state["pom_huge/c"],
    }
    xscave = float(fluxes["xscave"].value)
    if min(xscave, mineral, *particles.values()) <= 0.0:
        raise AssertionError("scavenging retention needs iron scavenged by every particle type")
    # rn_scmfer is 0, so every particle scavenges in proportion to its concentration
    for pool, amount in particles.items():
        actual = float(fluxes[f"xscave_to_{pool}"].value)
        expected = 0.5 * xscave * amount / sum(particles.values())
        if not math.isclose(actual, expected, rel_tol=1.0e-12):
            raise AssertionError(
                f"scavenged iron kept on {pool}: {actual:.6e} mol Fe L-1 d-1, expected {expected:.6e}"
            )
    print("PASS rn_scaveff keeps scavenged iron on POC, HOC, and GOC with its calcite and opal")


def check_iron_floor(library: Path) -> None:
    """Dissolved iron at or below the 1e-13 floor creates no iron in the closed 0-D cell."""
    model = pyfabm.Model(str(ROOT / "testcases/0d_conservation/fabm.yaml"), libname=str(library))
    configure(model)
    iron = [quantity.name for quantity in model.conserved_quantities].index("total_iron")
    fer = [variable.path for variable in model.state_variables].index("fer/fe")
    base = model.state.copy()
    dt = 3600.0
    for value in (0.0, 5.0e-14):
        state = base.copy()
        state[fer] = value
        model.state[:] = state
        rates = model.getRates(0.0)
        total = model.get_conserved_quantities()[iron]
        # total iron is linear in the state, so one Euler step gives its exact tendency
        model.state[:] = state + dt * rates
        model.getRates(0.0)
        relative = (model.get_conserved_quantities()[iron] - total) / total * 86400.0 / dt
        if abs(relative) > 1.0e-12:
            raise AssertionError(f"total iron changes by {relative:+.3e} per day at fer = {value:g}")
    print("PASS dissolved iron at or below the 1e-13 floor creates no iron")


def check_denitrification_cap(library: Path) -> None:
    """Without O2, denitrification uses at most the DIN present; the rest of the respiration still runs."""
    maximum_time_step = 7200.0
    model = pyfabm.Model(str(ROOT / "testcases/0d_conservation/fabm.yaml"), libname=str(library))
    scale_denit = model.findDiagnosticVariable("bgcnul/scale_denit")
    scale_denit.save = True
    configure(model, maximum_time_step=maximum_time_step)
    for name in PHYTOPLANKTON:
        if f"{name}/par" in model.dependencies:
            model.dependencies[f"{name}/par"].value = 0.0
    paths = [variable.path for variable in model.state_variables]
    din, oxy = paths.index("din/n"), paths.index("oxy/oxy")
    names = [quantity.name for quantity in model.conserved_quantities]
    base = model.state.copy()
    base[oxy] = 0.0

    def rates(state):
        model.state[:] = state
        return model.getRates(0.0)

    # (a) no nitrate left: DIN may not fall, however much is respired
    state = base.copy()
    state[din] = 0.0
    if rates(state)[din] < 0.0:
        raise AssertionError(f"DIN falls at DIN = 0 without O2: {rates(state)[din] * 86400:.3e} mol L-1 d-1")
    # (c) ample nitrate: denitrification is not capped
    state[din] = 20.0e-6
    rates(state)
    if float(scale_denit.value) != 1.0:
        raise AssertionError(f"denitrification capped with 20 uM DIN: scale_denit = {float(scale_denit.value)}")
    # (b) Euler steps at the limiter step from 0.1 uM: DIN stays at the floor, C and P are conserved
    state = base.copy()
    state[din] = 0.1e-6
    rates(state)
    initial = model.get_conserved_quantities().copy()
    lowest = state[din]
    for _ in range(int(10 * 86400 / maximum_time_step)):
        state = state + maximum_time_step * rates(state)
        lowest = min(lowest, state[din])
    rates(state)
    drift = dict(zip(names, (model.get_conserved_quantities() - initial) / np.abs(initial)))
    if lowest < 1.0e-10 * (1.0 - 1.0e-9):
        raise AssertionError(f"DIN fell to {lowest:.3e} mol L-1 in an anoxic cell")
    for name in ("total_carbon", "total_phosphorus"):
        if abs(drift[name]) > 1.0e-12:
            raise AssertionError(f"{name} drift {drift[name]:.3e} in the anoxic cell")
    print(f"PASS denitrification is capped at the DIN present (lowest DIN {lowest:.2e} mol L-1 over 10 anoxic days)")


def check_n2_fixation_alkalinity(library: Path) -> None:
    """Nitrogen fixed from N2 adds no alkalinity, also where bgcnul cuts the fixers' growth."""
    model = pyfabm.Model(str(ROOT / "testcases/0d_conservation/fabm.yaml"), libname=str(library))
    scale_po4 = model.findDiagnosticVariable("bgcnul/scale_po4")
    scale_po4.save = True
    configure(model)
    index = {variable.path: i for i, variable in enumerate(model.state_variables)}
    nitrogen = [quantity.name for quantity in model.conserved_quantities].index("total_nitrogen")
    # Alkalinity falls by one per NO3 released, 7 per PO4 (with sulfate) and two per CaCO3 formed.
    # CaCO3 follows from DIC and PO4; GON - 16/122 GOC takes out the variable N:C of large particles.
    weights = {
        "tal/tal": 1.0, "din/n": 1.0, "po4/p": 7.0 + 2.0 * 122.0, "dic/c": -2.0,
        "pom_large/n": 1.0, "pom_large/c": -16.0 / 122.0,
    }
    ample = model.state.copy()
    cut = ample.copy()
    for path, i in index.items():
        if path.split("/", 1)[0] in PHYTOPLANKTON:
            cut[i] *= 1.0e4
    for path, value in {"din/n": 1.0e-6, "po4/p": 1.0e-7, "fer/fe": 1.0e-9, "sil/si": 1.0e-3}.items():
        cut[index[path]] = value

    worst = 0.0
    for label, state, limited in (("ample nutrients", ample, False), ("growth cut by bgcnul", cut, True)):
        model.state[:] = state
        rates = model.getRates(0.0).copy() * 86400.0
        if (float(scale_po4.value) < 1.0) != limited:
            raise AssertionError(f"{label}: scale_po4 is {float(scale_po4.value):.3g}")
        before = model.get_conserved_quantities()[nitrogen]
        model.state[:] = state + rates
        model.getRates(0.0)
        fixed = (model.get_conserved_quantities()[nitrogen] - before) / (1.0e6 * ENVIRONMENT["cell_thickness"])
        unexplained = sum(weight * rates[index[path]] for path, weight in weights.items())
        if fixed <= 0.0 or abs(unexplained) > 1.0e-6 * fixed:
            raise AssertionError(
                f"{label}: {unexplained:.3e} mol L-1 d-1 of alkalinity without a source, with {fixed:.3e} of N2 fixed"
            )
        worst = max(worst, abs(unexplained) / fixed)
    print(f"PASS nitrogen fixed from N2 adds no alkalinity, with and without bgcnul's cut ({worst:.0e} per N fixed)")


def check_caco3_dissolution(library: Path) -> None:
    """CaCO3 dissolves at k*C*(1-omega)**n in the water column and the sediment."""
    with (ROOT / "testcases/0d_conservation/fabm.yaml").open() as stream:
        config = yaml.safe_load(stream)
    parameters = config["instances"]["caco3_dissolution"]["parameters"]
    n = float(parameters["rn_lyoco3"])
    model = pyfabm.Model(config, libname=str(library))
    diagnostics = {
        name: model.findDiagnosticVariable(name)
        for name in ("carbonate/omega_cal", "carbonate/omega_ara",
                     "caco3_dissolution/cal_diss", "caco3_dissolution/ara_diss")
    }
    for variable in diagnostics.values():
        variable.save = True
    configure(model)
    # undersaturate the water and give both pools calcite and aragonite
    values = {"dic/c": 1.05 * float(model.findStateVariable("tal/tal").value),
              "pom_large/cal": 1.0e-6, "pom_large/ara": 1.0e-6,
              "sediment/sed_cal": 1.0e-3, "sediment/sed_ara": 1.0e-3}
    for name, value in values.items():
        model.findStateVariable(name).value = value
    rates = dict(zip((variable.path for variable in model.state_variables), model.getRates(0.0)))
    for mineral, k in (("cal", parameters["rn_lyscal"]), ("ara", parameters["rn_lysara"])):
        omega = float(diagnostics[f"carbonate/omega_{mineral}"].value)
        if not 0.0 < omega < 1.0:
            raise AssertionError(f"the dissolution test needs undersaturated water, omega_{mineral} = {omega:.3f}")
        water = float(diagnostics[f"caco3_dissolution/{mineral}_diss"].value)
        expected = float(k) * values[f"pom_large/{mineral}"] * (1.0 - omega) ** n
        if not math.isclose(water, expected, rel_tol=1.0e-12):
            raise AssertionError(f"water-column {mineral} dissolution {water:.6e} mol L-1 d-1, expected {expected:.6e}")
        # nothing sinks in the closed config, so the sediment pool only dissolves
        sediment = -rates[f"sediment/sed_{mineral}"] * 86400.0
        expected = float(k) * values[f"sediment/sed_{mineral}"] * (1.0 - omega) ** n
        if not math.isclose(sediment, expected, rel_tol=1.0e-12):
            raise AssertionError(f"sediment {mineral} dissolution {sediment:.6e} mol m-2 d-1, expected {expected:.6e}")
    print(f"PASS CaCO3 dissolves at k*C*(1-omega)**{n:g} in the water column and the sediment")


def check_aggregation_turbulence(library: Path) -> None:
    """Turbulent aggregation scales by min(avt/5e-4, 1) as NEMO bgcsnk.F90:125-149, else by the mixed layer."""
    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        config = yaml.safe_load(stream)
    config["instances"]["aggregation"]["parameters"]["rn_turbmin"] = 0.024
    mld_name = "mixed_layer_thickness_defined_by_vertical_tracer_diffusivity"

    def xaggdoc(depth, avt=None, mld=None):
        model = pyfabm.Model(config, libname=str(library))
        # an optional host field stays unavailable unless linked before start
        for name, value in (("vertical_tracer_diffusivity", avt), (mld_name, mld)):
            if value is not None:
                model.dependencies[name].value = value
        diagnostic = model.findDiagnosticVariable("aggregation/xaggdoc")
        diagnostic.save = True
        configure(model)
        model.dependencies["depth"].value = depth
        model.getRates(0.0)
        return float(diagnostic.value)

    # xaggdoc is linear in the factor; with neither field it is rn_turbf = 1
    full = xaggdoc(500.0)
    cases = {
        "avt 1e-5 inside the mixed layer": (xaggdoc(20.0, avt=1.0e-5, mld=50.0), 0.02),
        "avt 1e-3 below the mixed layer": (xaggdoc(500.0, avt=1.0e-3, mld=50.0), 1.0),
        "above the mixed layer": (xaggdoc(20.0, mld=50.0), 1.0),
        "below the mixed layer": (xaggdoc(500.0, mld=50.0), 0.024),
    }
    for case, (value, expected) in cases.items():
        if not math.isclose(value / full, expected, rel_tol=1.0e-12):
            raise AssertionError(f"{case}: turbulence factor {value / full:.6g}, expected {expected}")
    print("PASS turbulent aggregation follows min(avt/5e-4, 1), else 1 above the mixed layer and rn_turbmin below")


def check_rembac_q10(library: Path) -> None:
    """rn_q10rembac tilts the rn_rembac floor with temperature; the simulated bacteria are untouched."""
    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        config = yaml.safe_load(stream)
    config["instances"]["bacteria"]["parameters"].update({"rn_q10rembac": 2.0, "rn_trefbac": 10.0})
    model = pyfabm.Model(config, libname=str(library))
    remgoc = model.findDiagnosticVariable("bacteria/remgoc")
    remdoc = model.findDiagnosticVariable("bacteria/remdoc")
    remgoc.save = remdoc.save = True
    configure(model)
    rates = {}
    for temperature in (10.0, 20.0):
        model.dependencies["temperature"].value = temperature
        model.getRates(0.0)
        rates[temperature] = (float(remgoc.value), float(remdoc.value))
    if min(rates[10.0]) <= 0.0:
        raise AssertionError("the floor test needs bacterial uptake of GOC and DOC")
    # the Gaussian growth function (rn_mutbac 15.2, rn_mudbac 30.5) still applies to both
    tgf = {t: math.exp(-((t - 15.2) / 30.5) ** 2) for t in (10.0, 20.0)}
    expected_particle = 2.0 * tgf[20.0] / tgf[10.0]   # floor doubled per 10 degC above rn_trefbac
    expected_doc = tgf[20.0] / tgf[10.0]              # DOC uptake uses the real bacteria: no tilt
    particle = rates[20.0][0] / rates[10.0][0]
    doc = rates[20.0][1] / rates[10.0][1]
    if not math.isclose(particle, expected_particle, rel_tol=1.0e-9):
        raise AssertionError(f"GOC uptake 20/10 degC: {particle:.6f}, expected {expected_particle:.6f}")
    if not math.isclose(doc, expected_doc, rel_tol=1.0e-9):
        raise AssertionError(f"DOC uptake 20/10 degC: {doc:.6f}, expected {expected_doc:.6f}")
    print("PASS rn_q10rembac doubles the particle floor per 10 degC and leaves DOC uptake alone")


def check_eppley_q10(library: Path) -> None:
    """eppley_t_scale with rn_mut* 0 and bp = Q10**0.1 is PlankTOM6 nn_tgfunc 1: rate = mu0*Q10**(T/10)."""
    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        config = yaml.safe_load(stream)
    instances = config["instances"]
    q10 = {"eppley_t_scale": True, "eppley_bp": 2.0 ** 0.1}
    instances["pro"]["parameters"].update(q10, rn_mutpft=0.0)
    instances["bacteria"]["parameters"].update(q10, rn_mutbac=0.0)
    instances["sediment"]["parameters"].update(q10, rn_mutbac=0.0)
    instances["sediment"].setdefault("initialization", {})["sed_poc"] = 1.0e-3
    model = pyfabm.Model(config, libname=str(library))
    graze = model.findDiagnosticVariable("pro/graze_bac")
    remdoc = model.findDiagnosticVariable("bacteria/remdoc")
    deposition = model.findDiagnosticVariable("pom_small/bottom_c_flux")
    graze.save = remdoc.save = deposition.save = True
    configure(model)
    names = [variable.path for variable in model.state_variables]
    rates = {}
    for temperature in (10.0, 20.0):
        model.dependencies["temperature"].value = temperature
        sed_poc = model.getRates(0.0)[names.index("sediment/sed_poc")]
        # sed_poc gains the POC deposited (implicit sinking carries the step's new POC down) and loses the remineralisation
        rates[temperature] = (float(graze.value), float(remdoc.value), float(deposition.value) - float(sed_poc))
    if min(rates[10.0]) <= 0.0:
        raise AssertionError(f"the Q10 test needs grazing, DOC uptake and sediment remineralisation: {rates[10.0]}")
    for label, low, high in zip(("PRO grazing", "bacterial DOC uptake", "sediment POC remineralisation"),
                                rates[10.0], rates[20.0]):
        if not math.isclose(high / low, 2.0, rel_tol=1.0e-9):
            raise AssertionError(f"{label} 20/10 degC: {high / low:.9f}, expected 2")
    print("PASS eppley_t_scale gives PRO grazing, bacterial uptake and sediment remineralisation a Q10 of 2")


def check_daylight(library: Path) -> None:
    """With a uea/daylight instance, phytoplankton growth and chlorophyll synthesis are daily means over
    NEMO sbcdcy's cos-zenith day. The reference recovers r = perfrm/pctnut from the run without it
    and integrates with scipy."""
    from scipy.integrate import quad
    from scipy.optimize import brentq

    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        config = yaml.safe_load(stream)
    thmphy = float(config["instances"]["dia"]["parameters"]["rn_thmphy"])

    def rates(diurnal, latitude=50.0, yday=0.0):
        cfg = copy.deepcopy(config)
        if diurnal:
            cfg["instances"] = {"daylight": {"model": "uea/daylight", "parameters": {"year_days": 360.0}},
                                **cfg["instances"]}
        model = pyfabm.Model(cfg, libname=str(library))
        if diurnal:
            model.dependencies["number_of_days_since_start_of_the_year"].value = yday
        names = ["dia/growth_c", "dia/growth_chl"] + (["daylight/day_fraction"] if diurnal else [])
        found = [model.findDiagnosticVariable(name) for name in names]
        for variable in found:
            variable.save = True
        configure(model)
        if diurnal:
            model.dependencies["latitude"].value = latitude
        model.getRates(0.0)
        return [float(variable.value) for variable in found]

    def day(latitude, yday):
        dec = math.radians(-23.5) * math.cos(2 * math.pi * (math.floor(yday) + 12) / 360.0)
        a = math.sin(math.radians(latitude)) * math.sin(dec)
        b = math.cos(math.radians(latitude)) * math.cos(dec)
        h = math.pi if a >= b else 0.0 if a <= -b else math.acos(-a / b)
        return a, b, h, (a * h + b * math.sin(h)) / math.pi

    growth_off, chl_off = rates(False)
    r = brentq(lambda x: -math.expm1(-x) / x - chl_off / growth_off / thmphy, 1e-9, 1e3)
    capacity = growth_off / -math.expm1(-r)              # pctnut * c
    if not 0.2 < r < 50:
        raise AssertionError(f"the diurnal test needs moderate light saturation, r = {r}")
    for latitude, yday in ((50.0, 171.0), (0.0, 80.0), (80.0, 171.0), (80.0, 351.0)):
        a, b, h, mean = day(latitude, yday)
        growth_on, chl_on, dayfrac = rates(True, latitude, yday)
        if not math.isclose(dayfrac, h / math.pi, rel_tol=1e-12, abs_tol=1e-15):
            raise AssertionError(f"day fraction at {latitude} N day {yday}: {dayfrac}, expected {h / math.pi}")
        if h == 0.0:
            if growth_on != 0.0 or chl_on != 0.0:
                raise AssertionError(f"polar night {latitude} N day {yday}: growth {growth_on}, chl {chl_on}")
            continue
        light = lambda x: (a + b * math.cos(x)) / mean
        xday = quad(lambda x: -math.expm1(-r * light(x)), 0.0, h, limit=200)[0]
        chlday = quad(lambda x: math.expm1(-r * light(x)) ** 2 / (r * light(x)), 0.0, h, limit=200)[0]
        expected = (capacity * xday / math.pi, thmphy * chlday / xday)
        for label, value, ref in (("growth", growth_on, expected[0]), ("chl:growth", chl_on / growth_on, expected[1])):
            if not math.isclose(value, ref, rel_tol=2.0e-3):
                raise AssertionError(f"{label} at {latitude} N day {yday}: {value:.6g}, expected {ref:.6g}")
    print(f"PASS uea/daylight: phytoplankton growth is the daily mean over NEMO's cos-zenith day (r = {r:.2f}, polar night zero)")


def check_rematt_separated(library: Path) -> None:
    """rn_rematt > 0: particles are remineralised by free-living bacteria (no floor) plus an attached term
    rn_rematt*tgf*o2fac*Q10-factor*X, first order and without food saturation."""
    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        config = yaml.safe_load(stream)

    def rates(parameters, temperature=None):
        trial = copy.deepcopy(config)
        trial["instances"]["bacteria"]["parameters"].update(parameters)
        model = pyfabm.Model(trial, libname=str(library))
        remgoc = model.findDiagnosticVariable("bacteria/remgoc")
        remdoc = model.findDiagnosticVariable("bacteria/remdoc")
        remgoc.save = remdoc.save = True
        configure(model)
        if temperature is not None:
            model.dependencies["temperature"].value = temperature
        model.getRates(0.0)
        state = {variable.path: float(variable.value) for variable in model.state_variables}
        return float(remgoc.value), float(remdoc.value), state

    rate = 0.2
    free, doc_free, state = rates({"rn_rembac": 0.0})            # NEMO code with no floor: free-living only
    one, doc_one, _ = rates({"rn_rematt": rate})
    two, _, _ = rates({"rn_rematt": 2.0 * rate})
    if not math.isclose(one - free, two - one, rel_tol=1.0e-9):
        raise AssertionError(f"attached term not linear in rn_rematt or free-living term changed: {one - free:.6e} vs {two - one:.6e}")
    oxy = next(value for path, value in state.items() if path.endswith("oxy"))
    tgf = math.exp(-((14.0 - 15.2) / 30.5) ** 2)
    o2fac = (oxy + 3.0e-6) / (10.0e-6 + oxy)
    expected = rate * tgf * o2fac * state["pom_large/c"]
    if not math.isclose(one - free, expected, rel_tol=1.0e-6):
        raise AssertionError(f"attached GOC remineralisation {one - free:.6e}, expected {expected:.6e}")
    if not math.isclose(doc_one, doc_free, rel_tol=1.0e-12):
        raise AssertionError(f"DOC uptake changed with rn_rematt: {doc_one:.6e} against {doc_free:.6e}")
    attached = {}
    for temperature in (10.0, 20.0):
        q10 = {"rn_q10rembac": 2.0, "rn_trefbac": 10.0}
        free_t, _, _ = rates({**q10, "rn_rembac": 0.0}, temperature)
        sep_t, _, _ = rates({**q10, "rn_rematt": rate}, temperature)
        attached[temperature] = sep_t - free_t
    tgf_t = {t: math.exp(-((t - 15.2) / 30.5) ** 2) for t in (10.0, 20.0)}
    ratio, expected_ratio = attached[20.0] / attached[10.0], 2.0 * tgf_t[20.0] / tgf_t[10.0]
    if not math.isclose(ratio, expected_ratio, rel_tol=1.0e-9):
        raise AssertionError(f"attached term 20/10 degC with Q10 2: {ratio:.6f}, expected {expected_ratio:.6f}")
    # the attached term goes through the same bookkeeping, so the closed case must still conserve C, P, Si, Fe
    with (ROOT / "testcases/0d_conservation/fabm.yaml").open() as stream:
        closed = yaml.safe_load(stream)
    closed["instances"]["bacteria"]["parameters"]["rn_rematt"] = rate
    model = pyfabm.Model(closed, libname=str(library))
    configure(model, maximum_time_step=300.0)
    _, totals = integrate(model, inventories=True)
    relative = (totals - totals[0]) / np.abs(totals[0])
    drift = dict(zip([quantity.name for quantity in model.conserved_quantities], np.max(np.abs(relative), axis=0)))
    for name in ("total_carbon", "total_phosphorus", "total_silicate", "total_iron"):
        if drift[name] > 1.0e-10:
            raise AssertionError(f"{name} drift {drift[name]:.3e} with rn_rematt exceeds 1e-10")
    print("PASS rn_rematt adds a first-order attached term to free-living bacteria, with the Q10, leaving DOC uptake "
          f"alone; closed case conserves C, P, Si, Fe (max drift {max(drift[n] for n in ('total_carbon', 'total_phosphorus', 'total_silicate', 'total_iron')):.1e})")


def check_coastal_iron(library: Path) -> None:
    """Coastal release of iron, as in NEMO PlankTOM trcini_planktom.F90:258-366."""
    rn_sedfer = parse_namelist(NAMELIST)["rn_sedfer"][0]

    def fer_rate(depth: float, fraction: float | None) -> float:
        model = pyfabm.Model(str(ROOT / "testcases/fabm_0d.yaml"), libname=str(library))
        if fraction is not None:
            # optional input: it must be provided before the model starts
            model.dependencies["iron/coastal_sediment_fraction"].value = fraction
        configure(model)
        model.dependencies["depth"].value = depth
        paths = [variable.path for variable in model.state_variables]
        return float(model.getRates(0.0)[paths.index("fer/fe")])

    def depth_factor(depth: float) -> float:
        expide = min(8.0, (depth / 500.0) ** -1.5)
        denitide = -0.9543 + 0.7662 * math.log(expide) - 0.235 * math.log(expide) ** 2
        return math.exp(denitide) / 0.6858

    for depth, fraction in ((5.0, 1.0), (1000.0, 1.0), (1000.0, 0.25)):
        actual = fer_rate(depth, fraction) - fer_rate(depth, None)
        expected = (
            rn_sedfer * fraction * depth_factor(depth) / ENVIRONMENT["cell_thickness"] / 86400.0
        )
        if not math.isclose(actual, expected, rel_tol=1.0e-9):
            raise AssertionError(
                f"coastal iron release at {depth} m with fraction {fraction}: "
                f"{actual:.6e} mol Fe L-1 s-1, expected {expected:.6e}"
            )
    if fer_rate(5.0, 0.0) != fer_rate(5.0, None):
        raise AssertionError("a cell without sea floor must release no iron")
    print(
        "PASS coastal release of iron follows rn_sedfer, sea-floor fraction and depth "
        f"(1.0 at 5 m, {depth_factor(1000.0):.4f} at 1000 m)"
    )


def carbonate_mocsy_config(temperature_type: str) -> dict:
    return {"instances": {
        "dic": {"model": "uea/tracer", "parameters": {"has_carbon": True, "is_dic": True}},
        "tal": {"model": "uea/tracer", "parameters": {"has_alkalinity": True}},
        "sil": {"model": "uea/tracer", "parameters": {"has_silicon": True}},
        "po4": {"model": "uea/tracer", "parameters": {"has_phosphorus": True}},
        "carbonate": {"model": "uea/carbonate_mocsy", "parameters": {"temperature_type": temperature_type}},
    }}


def carbonate_mocsy(library: Path, environment: dict, state: dict, *,
                    temperature_type: str = "Tinsitu", **forcing):
    """Evaluate one tracer-only uea/carbonate_mocsy cell; return the model and its rates."""
    model = pyfabm.Model(carbonate_mocsy_config(temperature_type), libname=str(library))
    for variable in model.diagnostic_variables:
        variable.save = True
    model.cell_thickness = ENVIRONMENT["cell_thickness"]
    for name, value in {**CARBONATE_FORCING, **environment, **forcing}.items():
        model.dependencies[name].value = value
    if not model.start():
        raise AssertionError("uea/carbonate_mocsy has unmet dependencies")
    for name, value in state.items():
        model.findStateVariable(name).value = value
    rates = dict(zip((variable.path for variable in model.state_variables), model.getRates(0.0)))
    return model, rates


def check_carbonate_mocsy(library: Path) -> None:
    """uea/carbonate_mocsy matches PyCO2SYS, survives zero DIC and passes its CO2 flux to DIC."""

    def value(model: pyfabm.Model, name: str) -> float:
        return float(model.findDiagnosticVariable(f"carbonate/{name}").value)

    for case, (environment, state, expected) in CARBONATE_REFERENCE.items():
        model, _ = carbonate_mocsy(library, environment, state)
        if abs(value(model, "pH") - expected["pH"]) > 1.0e-4:
            raise AssertionError(f"{case} pH {value(model, 'pH'):.6f}, PyCO2SYS {expected['pH']:.6f}")
        for name in ("co3", "omega_cal", "omega_ara"):
            if not math.isclose(value(model, name), expected[name], rel_tol=1.0e-3):
                raise AssertionError(f"{case} {name} {value(model, name):.6e}, PyCO2SYS {expected[name]:.6e}")

    # the TMM passes potential temperature: 2 degC at 4000 dbar is 2.34 degC in situ
    environment, state, expected = CARBONATE_REFERENCE["deep"]
    model, _ = carbonate_mocsy(library, environment, state, temperature_type="Tpot")
    if not value(model, "omega_cal") > 1.003 * expected["omega_cal"]:
        raise AssertionError(f"Tpot omega_cal {value(model, 'omega_cal'):.6f} shows no in-situ conversion")

    # the host clamps negative DIC to zero, where mocsy alone returns its 1e20 land marker
    environment, state, _ = CARBONATE_REFERENCE["surface"]
    model, _ = carbonate_mocsy(library, environment, {**state, "dic/c": 0.0})
    names = ("pH", "hi", "co3", "hco3", "omega_cal", "omega_ara", "pco2", "co2_flux")
    if not all(math.isfinite(value(model, name)) and abs(value(model, name)) < 1.0e10 for name in names):
        raise AssertionError(f"zero DIC gives {[value(model, name) for name in names]}")

    # outgassing at 10 m/s; mocsy 2.4.1 flxco2 alone gives -3.694563e-7 mol m-2 s-1 here
    model, rates = carbonate_mocsy(library, environment, state, wind_speed=10.0)
    flux = value(model, "co2_flux")
    if not (value(model, "dpco2") > 0.0 and math.isclose(flux, -3.694563e-7, rel_tol=1.0e-6)):
        raise AssertionError(f"CO2 flux {flux:.6e} mol m-2 s-1 at dpCO2 {value(model, 'dpco2'):.3f}")
    surface_flux = rates["dic/c"] * ENVIRONMENT["cell_thickness"]
    if not math.isclose(surface_flux, 1.0e-3 * flux, rel_tol=1.0e-12):
        raise AssertionError(f"DIC surface flux {surface_flux:.6e} mol L-1 m s-1, expected {1.0e-3 * flux:.6e}")

    try:
        pyfabm.Model(carbonate_mocsy_config("potential"), libname=str(library))
    except pyfabm.FABMException as error:
        if "temperature_type must be" not in str(error):
            raise
    else:
        raise AssertionError("an unknown temperature_type was accepted")
    print("PASS mocsy carbonate chemistry matches PyCO2SYS, survives zero DIC and feeds its CO2 flux to DIC")


def check_host(host: Path | None) -> None:
    if host is None:
        candidate = ROOT / "build-uea-planktom/test_host"
        host = candidate if candidate.exists() else None
    if host is None:
        print("SKIP host smoke test (pass --host to enable)")
        return
    environment = {
        "bottom_depth": 10.0,
        "cell_thickness": 10.0,
        "density": 1025.0,
        "depth": 5.0,
        "latitude": 50.0,
        "maximum_time_step": 300.0,
        "practical_salinity": 35.0,
        "pressure": 0.0,
        "surface_air_pressure": 101325.0,
        "surface_downwelling_shortwave_flux": 100.0,
        "temperature": 14.0,
    }
    with tempfile.TemporaryDirectory(prefix="fabm-planktom-host-") as directory:
        Path(directory, "environment.yaml").write_text(yaml.safe_dump(environment))
        result = subprocess.run(
            [
                str(host.resolve()),
                "-s",
                "-n",
                "1",
                "--nodiag",
                str(ROOT / "testcases/fabm.yaml"),
            ],
            cwd=directory,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=120,
        )
    if result.returncode or "Simulation complete." not in result.stdout:
        raise AssertionError(f"host smoke test failed:\n{result.stdout}")
    print("PASS standalone FABM host smoke test")


MACROZOO_PARTNERS = (("gel", "cru"), ("cru", "gel"))


def enable_macrozoo_split(config: dict) -> dict:
    """nn_morsqu 2: GEL and CRU share one implicit predator, split kill-the-winner."""
    instances = config["instances"]
    for name, partner in MACROZOO_PARTNERS:
        own, other = instances[name]["parameters"], instances[partner]["parameters"]
        own.update({"nn_morsqu": 2, "rn_mortor_partner": other["rn_mortor"],
                    "rn_motorc_partner": other["rn_motorc"]})
        instances[name].setdefault("coupling", {})["partner_c"] = f"{partner}/c"
    return config


def enable_fecap_ratio(config: dict) -> dict:
    """Iron cap on assimilation as the food's Fe:C relative to ferat3, in every zooplankton and in bgcnul."""
    for name in (*ZOOPLANKTON, "bgcnul"):
        config["instances"][name]["parameters"]["ln_fecap_ratio"] = True
    return config


def check_macrozoo_split(library: Path) -> None:
    """nn_morsqu 2 keeps the nn_morsqu 0 predator's total intake and splits it between GEL and CRU
    in proportion to rn_mortor*rn_motorc**T*(c - rn_gramin)**2."""
    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        base = yaml.safe_load(stream)
    split = enable_macrozoo_split(copy.deepcopy(base))

    def tor(config, gel_c, cru_c):
        model = pyfabm.Model(copy.deepcopy(config), libname=str(library))
        diagnostics = [model.findDiagnosticVariable(f"{name}/tor") for name in ("gel", "cru")]
        for diagnostic in diagnostics:
            diagnostic.save = True
        configure(model)
        model.findStateVariable("gel/c").value = gel_c
        model.findStateVariable("cru/c").value = cru_c
        model.getRates(0.0)
        return tuple(float(diagnostic.value) for diagnostic in diagnostics)

    old, new = tor(base, 2.0e-7, 0.0), tor(split, 2.0e-7, 0.0)
    if not (old[0] > 0.0 and math.isclose(new[0], old[0], rel_tol=1.0e-12) and new[1] == 0.0):
        raise AssertionError(f"GEL alone: tor {new} with the split, {old} without")
    old, new = tor(base, 2.0e-7, 5.0e-7), tor(split, 2.0e-7, 5.0e-7)
    if not math.isclose(sum(new), sum(old), rel_tol=1.0e-12):
        raise AssertionError(f"predator intake {sum(new):.6e} with the split, {sum(old):.6e} without")
    p = {name: base["instances"][name]["parameters"] for name in ("gel", "cru")}
    weight = {name: p[name]["rn_mortor"] * p[name]["rn_motorc"] ** ENVIRONMENT["temperature"]
              * (c - p[name]["rn_gramin"]) ** 2 for name, c in (("gel", 2.0e-7), ("cru", 5.0e-7))}
    if not math.isclose(new[0] / new[1], weight["gel"] / weight["cru"], rel_tol=1.0e-9):
        raise AssertionError(f"GEL/CRU loss {new[0] / new[1]:.6e}, expected {weight['gel'] / weight['cru']:.6e}")
    old, new = tor(base, 1.0e-9, 1.0e-6), tor(split, 1.0e-9, 1.0e-6)
    if not new[0] < 0.01 * old[0]:
        raise AssertionError(f"rare GEL loses {new[0] / old[0]:.3e} of its unsplit loss, expected < 1 %")
    print(f"PASS nn_morsqu 2 keeps the predator's intake, splits it by a*c**2 and spares a rare group "
          f"({new[0] / old[0]:.1e} of its unsplit loss at 1/1000 of its partner)")


def check_mokzoo(library: Path) -> None:
    """rn_mokzoo, the half-saturation of the implicit predator (NEMO bgclos.F90 zmokcru/zmokgel, 20e-6),
    scales the closure loss as (20e-6 + c')/(rn_mokzoo + c')."""
    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        base = yaml.safe_load(stream)
    gel_c = 2.0e-7

    def gel_tor(config):
        model = pyfabm.Model(copy.deepcopy(config), libname=str(library))
        diagnostic = model.findDiagnosticVariable("gel/tor")
        diagnostic.save = True
        configure(model)
        model.findStateVariable("gel/c").value = gel_c
        model.getRates(0.0)
        return float(diagnostic.value)

    wide = copy.deepcopy(base)
    wide["instances"]["gel"]["parameters"]["rn_mokzoo"] = 40.0e-6
    cmp = gel_c - base["instances"]["gel"]["parameters"]["rn_gramin"]
    ratio, expected = gel_tor(wide) / gel_tor(base), (20.0e-6 + cmp) / (40.0e-6 + cmp)
    if not math.isclose(ratio, expected, rel_tol=1.0e-9):
        raise AssertionError(f"GEL loss with rn_mokzoo 40e-6 / default: {ratio:.9f}, expected {expected:.9f}")
    print(f"PASS rn_mokzoo sets the half-saturation of the closure loss (default 20e-6 as NEMO; 40e-6 gives {ratio:.3f})")


def check_fecap_ratio(library: Path) -> None:
    """ln_fecap_ratio: a group at 1e-11 mol C/L assimilates at rn_ggezoo, also after bgcnul's replay;
    the minfer floor of NEMO's form (bgcbio.F90:160-163) traps it near zero."""
    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        base = yaml.safe_load(stream)

    def rare_cru(config):
        model = pyfabm.Model(copy.deepcopy(config), libname=str(library))
        names = ("mgezoo", "ggezoo", "grazoc")
        diagnostics = [model.findDiagnosticVariable(f"cru/{name}") for name in names]
        for diagnostic in diagnostics:
            diagnostic.save = True
        configure(model)
        model.findStateVariable("cru/c").value = 1.0e-11   # below rn_gramin: no respiration, mortality or predation
        paths = [variable.path for variable in model.state_variables]
        rate = float(model.getRates(0.0)[paths.index("cru/c")])
        return rate, *(float(diagnostic.value) for diagnostic in diagnostics)

    rate, mgezoo, ggezoo, grazoc = rare_cru(enable_fecap_ratio(copy.deepcopy(base)))
    expected = ggezoo * grazoc / 86400.0
    if not (grazoc > 0.0 and math.isclose(mgezoo, ggezoo, rel_tol=1.0e-12)):
        raise AssertionError(f"rare CRU assimilates at {mgezoo:.3e}, expected rn_ggezoo {ggezoo:.3e}")
    if not math.isclose(rate, expected, rel_tol=1.0e-9):
        raise AssertionError(f"rare CRU grows at {rate:.6e} mol C L-1 s-1 after bgcnul, expected {expected:.6e}")
    trapped = rare_cru(base)[0]
    if not trapped < 0.01 * expected:
        raise AssertionError(f"without ln_fecap_ratio rare CRU grows at {trapped / expected:.3e} of the free rate")
    print(f"PASS ln_fecap_ratio lets a group at 1e-11 mol C/L assimilate at rn_ggezoo "
          f"(minfer form: {trapped / expected:.1e} of that rate)")


def check_macrozoo_split_conservation(library: Path) -> None:
    """The closed case conserves C, P, Si and Fe with nn_morsqu 2 and ln_fecap_ratio on."""
    with (ROOT / "testcases/0d_conservation/fabm.yaml").open() as stream:
        closed = enable_fecap_ratio(enable_macrozoo_split(yaml.safe_load(stream)))
    model = pyfabm.Model(closed, libname=str(library))
    configure(model, maximum_time_step=300.0)
    history, totals = integrate(model, inventories=True)
    paths = [variable.path for variable in model.state_variables]
    if not (history[-1, paths.index("gel/c")] > 0.0 and history[-1, paths.index("cru/c")] > 0.0):
        raise AssertionError("the closed case must keep both GEL and CRU to test the split")
    relative = (totals - totals[0]) / np.abs(totals[0])
    drift = dict(zip([quantity.name for quantity in model.conserved_quantities], np.max(np.abs(relative), axis=0)))
    names = ("total_carbon", "total_phosphorus", "total_silicate", "total_iron")
    for name in names:
        if drift[name] > 1.0e-10:
            raise AssertionError(f"{name} drift {drift[name]:.3e} with nn_morsqu 2 and ln_fecap_ratio exceeds 1e-10")
    print(f"PASS closed case conserves C, P, Si, Fe with nn_morsqu 2 and ln_fecap_ratio "
          f"(max drift {max(drift[name] for name in names):.1e})")


def check_macrozoo_own_biomass(library: Path) -> None:
    """nn_morsqu 1: the loss is rn_mortor*1e6*rn_motorc**T*(c - rn_gramin)**2, rn_mortor per umol C/L, whatever the other
    plankton are; a rate per mol C/L (2e4, as in older NEMO namelists) is refused."""
    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        config = yaml.safe_load(stream)
    parameters = config["instances"]["gel"]["parameters"]
    parameters.update({"nn_morsqu": 1, "rn_mortor": 0.02})
    gel_c = 2.0e-7

    def gel_tor(dia_c, cru_c):
        model = pyfabm.Model(copy.deepcopy(config), libname=str(library))
        diagnostic = model.findDiagnosticVariable("gel/tor")
        diagnostic.save = True
        configure(model)
        for path, value in (("gel/c", gel_c), ("dia/c", dia_c), ("cru/c", cru_c)):
            model.findStateVariable(path).value = value
        model.getRates(0.0)
        return float(diagnostic.value)

    expected = 0.02e6 * parameters["rn_motorc"] ** ENVIRONMENT["temperature"] * (gel_c - parameters["rn_gramin"]) ** 2
    for dia_c, cru_c in ((1.0e-7, 1.0e-8), (5.0e-6, 1.0e-6)):
        if not math.isclose(gel_tor(dia_c, cru_c), expected, rel_tol=1.0e-9):
            raise AssertionError(f"GEL loss {gel_tor(dia_c, cru_c):.6e} with dia {dia_c}, cru {cru_c}, expected {expected:.6e}")
    for key in ("rn_mortor", "rn_msqzoo"):
        stale = copy.deepcopy(config)
        stale["instances"]["gel"]["parameters"][key] = 2.0e4
        try:
            pyfabm.Model(stale, libname=str(library))
        except Exception:
            continue
        raise AssertionError(f"{key} 2e4, a rate per mol C/L, was accepted")
    print(f"PASS nn_morsqu 1 closure follows its own biomass only ({expected / gel_c:.2e} d-1 at {gel_c} mol C/L)")


def check_uvic_macrozoo() -> None:
    """The UVic setup ties GEL and CRU mortality to their own biomass (nn_morsqu 1), with no partner, and uses
    ln_fecap_ratio everywhere."""
    with (ROOT / "testcases/fabm_tmm_uvic.yaml").open() as stream:
        instances = yaml.safe_load(stream)["instances"]
    for name in ("gel", "cru"):
        own = instances[name]["parameters"]
        if own.get("nn_morsqu") != 1:
            raise AssertionError(f"UVic {name} nn_morsqu is {own.get('nn_morsqu')}, expected 1")
        if "partner_c" in instances[name].get("coupling", {}) or any(key.endswith("_partner") for key in own):
            raise AssertionError(f"UVic {name} still names a partner")
        if not 1.0e-3 < own["rn_mortor"] < 1.0:  # d-1 at 1 umol C/L and 0 degrees
            raise AssertionError(f"UVic {name} squared mortality is {own['rn_mortor']} d-1 (umol C/L)-1")
    missing = [name for name in (*ZOOPLANKTON, "bgcnul") if instances[name]["parameters"].get("ln_fecap_ratio") is not True]
    if missing:
        raise AssertionError(f"UVic ln_fecap_ratio missing on {missing}")
    print("PASS UVic GEL and CRU mortality follows their own biomass (nn_morsqu 1), and ln_fecap_ratio is on")


def check_zoo_mortality(library: Path) -> None:
    """rn_mlnzoo and rn_msqzoo add (rn_mlnzoo*c' + rn_msqzoo*1e6*c'**2)*rn_motorc**T to each group's loss, sent where its
    pellets go (with the N of GOC, the Fe, and the aragonite of pteropods) and nowhere else; both are 0 by default."""
    linear, squared, motorc = 0.02, 5.0e-3, 1.03
    with (ROOT / "testcases/0d_conservation/fabm.yaml").open() as stream:
        base = yaml.safe_load(stream)
    targets = {"pro": "pom_small", "pte": "pom_large", "mes": "pom_large", "gel": "pom_huge", "cru": "pom_huge"}

    def evaluate(config, name):
        model = pyfabm.Model(copy.deepcopy(config), libname=str(library))
        tor = model.findDiagnosticVariable(f"{name}/tor")
        tor.save = True
        configure(model, maximum_time_step=300.0)
        model.findStateVariable(f"{name}/c").value = 3.0e-7
        rates = model.getRates(0.0).copy()
        state, totals = model.state.copy(), []
        for value in (state, state + 300.0 * rates):
            model.state[:] = value
            model.getRates(0.0)
            totals.append(np.array(model.get_conserved_quantities()))
        paths = [variable.path for variable in model.state_variables]
        quantities = [quantity.name for quantity in model.conserved_quantities]
        return dict(zip(paths, rates * 86400.0)), float(tor.value), dict(zip(quantities, totals[1] - totals[0])), \
            dict(zip(quantities, totals[0]))

    for name, target in targets.items():
        parameters = base["instances"][name]["parameters"]
        changed = copy.deepcopy(base)
        changed["instances"][name]["parameters"].update({"rn_mlnzoo": linear, "rn_msqzoo": squared, "rn_motorc": motorc})
        reference = copy.deepcopy(base)
        if parameters["is_macrozoo"]:  # the same temperature factor on the closure in both
            reference["instances"][name]["parameters"]["rn_motorc"] = motorc
        off, tor_off, gain_off, total = evaluate(reference, name)
        on, tor_on, gain_on, _ = evaluate(changed, name)
        c = 3.0e-7 - parameters["rn_gramin"]
        loss = (linear * c + squared * 1.0e6 * c * c) * motorc ** ENVIRONMENT["temperature"]
        expected = {f"{name}/c": -loss, f"{target}/c": loss, f"{target}/fe": loss * parameters["ferat3"]}
        if target == "pom_large":
            expected["pom_large/n"] = loss * 16.0 / 122.0
        if parameters["produces_aragonite"]:
            aragonite, dissolved = loss * parameters["rn_pteara"], parameters["rn_disara"]
            expected.update({"pom_large/ara": (1.0 - dissolved) * aragonite, "dic/c": dissolved * aragonite,
                             "tal/tal": 2.0 * dissolved * aragonite})
        for path in on:
            if abs(on[path] - off[path] - expected.get(path, 0.0)) > 1.0e-9 * loss:
                raise AssertionError(f"{name} mortality changes {path} by {on[path] - off[path]:.6e} mol L-1 d-1, "
                                     f"expected {expected.get(path, 0.0):.6e}")
        for quantity in gain_on:
            if abs(gain_on[quantity] - gain_off[quantity]) > 1.0e-13 * abs(total[quantity]):
                raise AssertionError(f"{name} mortality creates {quantity}")
    print("PASS rn_mlnzoo and rn_msqzoo add a linear and a squared loss to every zooplankton, sent to its pellet pool")


def check_zoo_mortality_conservation(library: Path) -> None:
    """The closed case conserves C, P, Si and Fe with mortality on every zooplankton in a 30-day run, and also N
    (no N2 fixers, oxic water) in one step where the loss is so large that bgcnul must cut it and replay it."""
    with (ROOT / "testcases/0d_conservation/fabm.yaml").open() as stream:
        base = yaml.safe_load(stream)
    elements = ("total_carbon", "total_phosphorus", "total_silicate", "total_iron")

    def setup(linear, squared, step, saved=()):
        config = copy.deepcopy(base)
        for name in ZOOPLANKTON:
            config["instances"][name]["parameters"].update({"rn_mlnzoo": linear, "rn_msqzoo": squared})
        model = pyfabm.Model(config, libname=str(library))
        diagnostics = {name: model.findDiagnosticVariable(f"bgcnul/{name}") for name in saved}
        for diagnostic in diagnostics.values():
            diagnostic.save = True
        configure(model, maximum_time_step=step)
        return model, diagnostics

    def relative(model, totals, reference):
        names = [quantity.name for quantity in model.conserved_quantities]
        return dict(zip(names, np.max(np.abs((totals - reference) / reference), axis=0)))

    model, _ = setup(0.02, 5.0e-3, 300.0)
    _, totals = integrate(model, inventories=True)
    drift = relative(model, totals, totals[0])

    local = {"gon": "pom_large/n", "ara": "pom_large/ara", "poc": "pom_small/c", "goc": "pom_large/c", "hoc": "pom_huge/c",
             "sfe": "pom_small/fe", "bfe": "pom_large/fe", "ufe": "pom_huge/fe"}
    local = {f"{name}_local_tendency": path for name, path in local.items()}
    scales = [f"scale_zoo_{name}" for name in ZOOPLANKTON]
    model, saved = setup(50.0, 0.0, 7200.0, (*scales, *local))
    paths = [variable.path for variable in model.state_variables]
    model.findStateVariable("fix/c").value = 0.0
    model.findStateVariable("oxy/oxy").value = 3.0e-4
    rates = model.getRates(0.0).copy()
    cut = [float(saved[name].value) for name in scales]
    if not all(0.0 < scale < 1.0 for scale in cut):
        raise AssertionError(f"bgcnul did not cut the loss: {cut}")
    for name, path in local.items():
        actual = rates[paths.index(path)] * 86400.0
        if not math.isclose(float(saved[name].value), actual, rel_tol=1.0e-9):
            raise AssertionError(f"bgcnul {name} {float(saved[name].value):.6e} differs from the {path} rate {actual:.6e}")
    start, before = model.state.copy(), np.array(model.get_conserved_quantities())
    model.state[:] = start + 7200.0 * rates
    if min(model.state[paths.index(f"{name}/c")] for name in ZOOPLANKTON) < 0.0:
        raise AssertionError("a zooplankton group becomes negative in one step")
    model.getRates(0.0)
    cut = relative(model, np.array([model.get_conserved_quantities()]), before)
    for name in elements:
        if drift[name] > 1.0e-10:
            raise AssertionError(f"{name} drift {drift[name]:.3e} with zooplankton mortality exceeds 1e-10")
    for name in (*elements, "total_nitrogen"):
        if cut[name] > 1.0e-12:
            raise AssertionError(f"{name} changes by {cut[name]:.3e} when bgcnul cuts zooplankton mortality")

    # the N of the dead zooplankton must count as a source when bgcnul checks an almost empty GON pool
    for linear, expected in ((0.0, 0.0), (3.0, 1.0)):
        model, saved = setup(linear, 0.0, 7200.0, ("scale_gon",))
        for path, value in (("pom_large/n", 1.0e-13), ("pom_large/c", 2.0e-5), ("pom_small/c", 0.0), ("doc/c", 0.0),
                            ("pro/c", 2.0e-6), ("mes/c", 1.0e-6), ("pte/c", 0.0)):
            model.findStateVariable(path).value = value
        model.getRates(0.0)
        if float(saved["scale_gon"].value) != expected:
            raise AssertionError(f"scale_gon {float(saved['scale_gon'].value)} with rn_mlnzoo {linear}, expected {expected}")
    print(f"PASS closed case conserves C, P, Si, Fe with zooplankton mortality (max drift {max(drift[n] for n in elements):.1e})"
          f" and C, N, P, Si, Fe when bgcnul cuts it ({max(cut[n] for n in (*elements, 'total_nitrogen')):.1e})")


def check_respiration_additive(library: Path) -> None:
    """ln_resadd: growth is rn_ggezoo*G - R, the same for fed and hungry animals, where the default pays R out of
    excretion unless food is scarce; excretion is (1 - rn_unazoo - rn_ggezoo)*G; bgcnul's replay uses the same form."""
    with (ROOT / "testcases/0d_conservation/fabm.yaml").open() as stream:
        base = yaml.safe_load(stream)

    def evaluate(additive, values, step):
        config = copy.deepcopy(base)
        for name in (*ZOOPLANKTON, "bgcnul"):
            config["instances"][name]["parameters"].update({"ln_resadd": additive, "ln_fecap_ratio": True})
        model = pyfabm.Model(config, libname=str(library))
        wanted = [f"{name}/{key}" for name in ZOOPLANKTON
                  for key in ("grazoc", "reszoo", "mgezoo", "tor", "graze_goc", *(f"graze_{prey}" for prey in ZOOPLANKTON))]
        wanted += ["bgcnul/scale_gon", *(f"bgcnul/scale_zoo_{name}" for name in ZOOPLANKTON)]
        diagnostics = {name: model.findDiagnosticVariable(name) for name in wanted}
        for diagnostic in diagnostics.values():
            diagnostic.save = True
        configure(model, maximum_time_step=step)
        for path, value in values.items():
            model.findStateVariable(path).value = value
        rates = dict(zip([variable.path for variable in model.state_variables], model.getRates(0.0) * 86400.0))
        return rates, {name: float(diagnostic.value) for name, diagnostic in diagnostics.items()}

    replay = {"pom_large/n": 1.0e-13, "pom_large/c": 2.0e-5, "pom_large/fe": 2.0e-10, "pom_small/c": 0.0, "doc/c": 0.0,
              "pro/c": 2.0e-6, "mes/c": 1.0e-6, "pte/c": 1.0e-7}
    hungry = {f"{name}/c": 1.0e-9 for name in PHYTOPLANKTON}
    for values, label in (({}, "fed"), (hungry, "hungry"), (replay, "replay")):
        for additive in (False, True):
            rates, value = evaluate(additive, values, 7200.0 if label == "replay" else 300.0)
            if any(value[f"bgcnul/scale_zoo_{name}"] != 1.0 for name in ZOOPLANKTON):
                raise AssertionError(f"{label}: the {additive} case must not cut the zooplankton losses")
            if (value["bgcnul/scale_gon"] == 0.0) != (label == "replay"):
                raise AssertionError(f"{label}: scale_gon {value['bgcnul/scale_gon']}")
            for name in ZOOPLANKTON:
                parameters = base["instances"][name]["parameters"]
                grazed, respired = value[f"{name}/grazoc"], value[f"{name}/reszoo"]
                efficiency = lambda food: min(1.0 - parameters["rn_unazoo"],
                                              parameters["rn_ggezoo"] + (0.0 if additive else respired / (food + 1.0e-15)))  # rtrn
                if not math.isclose(value[f"{name}/mgezoo"], efficiency(grazed), rel_tol=1.0e-9):
                    raise AssertionError(f"{label} {name} mgezoo {value[f'{name}/mgezoo']:.6f} with ln_resadd {additive}, "
                                         f"expected {efficiency(grazed):.6f}")
                # bgcnul removes the grazing on GOC when GON is empty, and must recompute the efficiency on the rest
                final = grazed - (value[f"{name}/graze_goc"] if label == "replay" else 0.0)
                eaten = sum(value[f"{predator}/graze_{name}"] for predator in ZOOPLANKTON)
                expected = efficiency(final) * final - respired - value[f"{name}/tor"] - eaten
                if abs(rates[f"{name}/c"] - expected) > 1.0e-9 * (final + respired + eaten):
                    raise AssertionError(f"{label} {name} grows at {rates[f'{name}/c']:.6e} with ln_resadd {additive}, "
                                         f"expected {expected:.6e}")
    print("PASS ln_resadd makes growth rn_ggezoo*G - R, fed, hungry and in bgcnul's replay")


def check_respiration_additive_conservation(library: Path) -> None:
    """The closed case conserves C, P, Si and Fe with ln_resadd, in a 30-day run and when bgcnul cuts a large loss."""
    with (ROOT / "testcases/0d_conservation/fabm.yaml").open() as stream:
        base = yaml.safe_load(stream)
    names = ("total_carbon", "total_phosphorus", "total_silicate", "total_iron")

    def setup(linear, step):
        config = copy.deepcopy(base)
        for name in ZOOPLANKTON:
            config["instances"][name]["parameters"]["rn_mlnzoo"] = linear
        for name in (*ZOOPLANKTON, "bgcnul"):
            config["instances"][name]["parameters"]["ln_resadd"] = True
        model = pyfabm.Model(config, libname=str(library))
        configure(model, maximum_time_step=step)
        return model, [quantity.name for quantity in model.conserved_quantities]

    model, quantities = setup(0.0, 300.0)
    _, totals = integrate(model, inventories=True)
    drift = dict(zip(quantities, np.max(np.abs((totals - totals[0]) / totals[0]), axis=0)))
    model, quantities = setup(50.0, 7200.0)
    rates, before = model.getRates(0.0).copy(), np.array(model.get_conserved_quantities())
    model.state[:] = model.state + 7200.0 * rates
    model.getRates(0.0)
    cut = dict(zip(quantities, np.abs((np.array(model.get_conserved_quantities()) - before) / before)))
    for name in names:
        if drift[name] > 1.0e-10 or cut[name] > 1.0e-12:
            raise AssertionError(f"{name} with ln_resadd: 30-day drift {drift[name]:.3e}, cut loss {cut[name]:.3e}")
    print(f"PASS closed case conserves C, P, Si, Fe with ln_resadd (max drift {max(drift[n] for n in names):.1e})")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--library", type=Path, help="path to libfabm_0d_uea")
    parser.add_argument("--host", type=Path, help="path to FABM test_host")
    parser.add_argument("--skip-host", action="store_true")
    parser.add_argument("--update-reference", action="store_true")
    args = parser.parse_args()
    library = find_library(args.library)
    if args.update_reference:
        update_reference(library)
        return 0
    check_generated_configs()
    check_namelist_translation()
    check_configs(library)
    check_couplings(library)
    check_grazing_vector_validation(library)
    check_bgcnul(library)
    check_pom_column_limiter(library)
    check_implicit_sinking(library)
    check_reference(library)
    check_conservation(library)
    check_positivity_limiter(library)
    check_scavenging_retention(library)
    check_iron_floor(library)
    check_denitrification_cap(library)
    check_n2_fixation_alkalinity(library)
    check_caco3_dissolution(library)
    check_carbonate_mocsy(library)
    check_coastal_iron(library)
    check_aggregation_turbulence(library)
    check_rembac_q10(library)
    check_eppley_q10(library)
    check_daylight(library)
    check_rematt_separated(library)
    check_macrozoo_split(library)
    check_macrozoo_own_biomass(library)
    check_mokzoo(library)
    check_fecap_ratio(library)
    check_macrozoo_split_conservation(library)
    check_uvic_macrozoo()
    check_zoo_mortality(library)
    check_zoo_mortality_conservation(library)
    check_respiration_additive(library)
    check_respiration_additive_conservation(library)
    if args.skip_host:
        print("SKIP host smoke test (--skip-host)")
    else:
        check_host(args.host)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
