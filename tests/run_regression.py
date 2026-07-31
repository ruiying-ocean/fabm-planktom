#!/usr/bin/env python3
"""Dependency-light regression checks for FABM-PlankTOM."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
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
REFERENCE = ROOT / "tests/data/fabm_0d_30d.npz"
NAMELIST = ROOT / "namelist.trc.sms"
CONFIGS = (
    ROOT / "testcases/fabm.yaml",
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
        r"(?ms)^\s*((?:rn|nn)_[a-z0-9_]+)\s*=\s*(.*?)"
        r"(?=^\s*(?:rn|nn)_[a-z0-9_]+\s*=|^\s*/)",
        re.IGNORECASE,
    )

    def number(token: str) -> float:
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
    for field in ("rn_scofer", "rn_scmfer", "rn_ligfrn", "rn_ligfrs", "rn_ligdpn", "rn_ligdps", "rn_liglat"):
        check("iron", field, namelist[field][0])
    for field in ("rn_lyoco3", "rn_lyscal", "rn_lysara"):
        check("caco3_dissolution", field, namelist[field][0])
    check("silica_dissolution", "rn_remdsi", namelist["rn_remdsi"][0])
    check("sediment", "rn_kmobac", namelist["rn_kmobac"][0])
    check("sediment", "rn_remdsi", namelist["rn_remdsi"][0])
    check("pom_small", "ws", namelist["rn_snkpoc"][0])
    check("pom_huge", "ws", namelist["rn_snkhoc"][0])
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


def run_reference(library: Path):
    config = ROOT / "testcases/fabm_0d.yaml"
    model = pyfabm.Model(str(config), libname=str(library))
    configure(model)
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
    for name in ("total_carbon", "total_phosphorus", "total_silicate"):
        if maximum[name] > 1.0e-10:
            raise AssertionError(f"{name} drift {maximum[name]:.3e} exceeds 1e-10")
    final = dict(zip(names, relative[-1]))
    if not 1.0e-5 < final["total_nitrogen"] < 5.0e-5:
        raise AssertionError(f"unexpected nitrogen drift {final['total_nitrogen']:.3e}")
    if not -1.0e-2 < final["total_iron"] < 0.0:
        raise AssertionError(f"unexpected iron drift {final['total_iron']:.3e}")
    print(
        "PASS conservation "
        f"(C={final['total_carbon']:+.2e}, P={final['total_phosphorus']:+.2e}, "
        f"Si={final['total_silicate']:+.2e}, N={final['total_nitrogen']:+.2e}, "
        f"Fe={final['total_iron']:+.2e})"
    )


def check_pisces(library: Path) -> None:
    with (ROOT / "testcases/fabm_0d.yaml").open() as stream:
        config = yaml.safe_load(stream)
    iron = config["instances"]["iron"]
    iron["model"] = "uea/iron_pisces"
    iron["parameters"] = {"iron_source": 0.0, "default_maximum_time_step": 7200.0}
    iron["coupling"]["doc"] = "doc/c"
    model = pyfabm.Model(config, libname=str(library))
    configure(model)
    rates = model.getRates(0.0)
    if rates.size != 53 or not np.isfinite(rates).all():
        raise AssertionError("PISCES backend returned invalid rates")
    print("PASS PISCES iron backend starts with finite rates")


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
    check_grazing_vector_validation(library)
    check_reference(library)
    check_conservation(library)
    check_pisces(library)
    if args.skip_host:
        print("SKIP host smoke test (--skip-host)")
    else:
        check_host(args.host)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
