#!/usr/bin/env python3
"""Run FABM-PlankTOM with a UVic TMM configuration."""

from __future__ import annotations

import argparse
import datetime
import logging
from pathlib import Path

import cftime
import numpy as np
import pygetm.parallel
import xarray as xr


def _stdout_logger(level=logging.INFO, comm=pygetm.parallel.MPI.COMM_WORLD):
    handlers = [logging.StreamHandler()] if comm.rank == 0 else []
    logging.basicConfig(level=level, handlers=handlers, force=True)
    return logging.getLogger()


pygetm.parallel.get_logger = _stdout_logger

import fabmos
import fabmos.transport.tmm


ROOT = Path(__file__).resolve().parents[1]
CALENDAR = "360_day"


def climatology(path: Path, name: str, domain):
    return fabmos.transport.tmm.get_mat_array(
        str(path),
        name,
        domain._grid_file,
        times=fabmos.transport.tmm.climatology_times(CALENDAR),
    )


def main() -> int:
    if not hasattr(fabmos.transport.tmm.Simulator, "_repair_tracers"):
        raise SystemExit(
            "This fabmos does not repair negative tracers conservatively after "
            "transport, so FABM's clip would create mass. Use a fabmos that does: "
            "set PYTHONPATH to its source tree or reinstall it."
        )
    parser = argparse.ArgumentParser()
    parser.add_argument("domain", type=Path, help="UVic TMM configuration directory")
    parser.add_argument("output", type=Path)
    parser.add_argument("--years", type=int, default=10)
    parser.add_argument("--days", type=int, default=0, help="in addition to --years")
    parser.add_argument("--restart", type=Path, help="continue from this restart file")
    parser.add_argument("--save-restart", type=Path, help="write the final state here")
    parser.add_argument("--interval-days", type=int, default=30)
    parser.add_argument("--bgc-timestep", type=float, default=7200.0)
    parser.add_argument(
        "--fabm-yaml", type=Path, default=ROOT / "testcases/fabm_tmm_uvic.yaml"
    )
    args = parser.parse_args()

    domain_dir = args.domain.resolve()
    domain = fabmos.transport.tmm.create_domain(str(domain_dir))
    sim = fabmos.transport.tmm.Simulator(
        domain, calendar=CALENDAR, fabm=str(args.fabm_yaml.resolve())
    )

    qsr = climatology(
        domain_dir / "BiogeochemData/MEDUSA_input_data.mat", "qsr", domain
    )
    sim.fabm.get_dependency("surface_downwelling_shortwave_flux").set(
        qsr, on_grid=fabmos.input.OnGrid.ALL, climatology=True
    )
    sim.fabm.get_dependency("surface_air_pressure").set(101325.0)

    with xr.open_dataset(
        domain_dir / "BiogeochemData/MERRA2_DUST.MONTHLY_UVic.raw.nc"
    ) as dataset:
        dust_values = dataset["DEP"].load().values.astype(float)
    dust_values = np.nan_to_num(
        np.where(dust_values > 1.0e10, 0.0, dust_values), nan=0.0
    )
    dust = fabmos.transport.tmm._wrap_ongrid_array(
        dust_values,
        domain._grid_file,
        times=fabmos.transport.tmm.climatology_times(CALENDAR),
    )
    sim.fabm.get_dependency("dust/dust_deposition_flux").set(
        dust, on_grid=fabmos.input.OnGrid.ALL, climatology=True
    )

    # The river instance can be switched off in the FABM configuration (use: false)
    try:
        sim.fabm.model.dependencies.find("river/river_dic_flux")
    except KeyError:
        logging.getLogger().info("River instance disabled; no river forcing")
    else:
        with xr.open_dataset(
            domain_dir / "BiogeochemData/PlankTOM_RIVER_UVic.nc"
        ) as dataset:
            for channel in ("dic", "doc", "poc", "din", "po4", "sil", "fer"):
                values = np.nan_to_num(
                    dataset[f"river_{channel}_flux"].values.astype(float), nan=0.0
                )
                forcing = fabmos.transport.tmm._wrap_ongrid_array(
                    values, domain._grid_file
                )
                sim.fabm.get_dependency(f"river/river_{channel}_flux").set(
                    forcing, on_grid=fabmos.input.OnGrid.ALL
                )

    # Sea-floor fraction for the coastal release of iron (rn_sedfer), made from
    # NEMO's bathy.orca.nc by tools/make_coastal_fraction.py
    with xr.open_dataset(
        domain_dir / "BiogeochemData/PlankTOM_BATHY_UVic.nc"
    ) as dataset:
        sea_floor = fabmos.transport.tmm._wrap_ongrid_array(
            dataset["coastal_sediment_fraction"].values.astype(float),
            domain._grid_file,
        )
    sim.fabm.get_dependency("iron/coastal_sediment_fraction").set(
        sea_floor, on_grid=fabmos.input.OnGrid.ALL
    )

    # Observed initial state: WOA18 nutrients and oxygen, GLODAPv2 pre-industrial
    # DIC and alkalinity, Huang et al. (2022) dissolved iron, made by
    # tools/make_initial_state.py. All other state variables start from the
    # uniform values in the FABM configuration.
    with xr.open_dataset(
        domain_dir / "BiogeochemData/PlankTOM_INIT_UVic.nc"
    ) as dataset:
        for name, values in dataset.data_vars.items():
            sim[name].set(
                fabmos.transport.tmm._wrap_ongrid_array(
                    values.values.astype(float), domain._grid_file
                ),
                on_grid=fabmos.input.OnGrid.ALL,
            )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    output = sim.output_manager.add_netcdf_file(
        str(args.output),
        interval=args.interval_days,
        interval_units=fabmos.TimeUnit.DAYS,
        save_initial=False,
    )
    output.request(*sim.fabm.state_variables, time_average=True)
    diagnostics = [
        name
        for name in (
            "total_chlorophyll",
            "total_carbon",
            "total_nitrogen",
            "total_phosphorus",
            "total_silicate",
            "total_iron",
            # carbon fixation of each phytoplankton type, NEMO PlankTOM's PPT_*
            *(f"{pft}_growth_c" for pft in ("dia", "mix", "coc", "pic", "pha", "fix")),
            # sinking carbon flux at each cell's lower face; export is their sum
            *(f"{pom}_c_flux" for pom in ("pom_small", "pom_large", "pom_huge")),
        )
        if name in sim.output_manager.fields
    ]
    if diagnostics:
        output.request(*diagnostics, time_average=True)

    start = cftime.datetime(2000, 1, 1, calendar=CALENDAR)
    if args.restart:
        # replaces the whole initial state, and continues from the time in the file
        start = sim.load_restart(args.restart)
    if args.save_restart:
        sim.output_manager.add_restart(str(args.save_restart))
    stop = start + datetime.timedelta(days=360 * args.years + args.days)
    sim.start(
        start,
        timestep=args.bgc_timestep,
        transport_timestep=domain._delta_t,
    )
    while sim.time < stop:
        sim.advance()
    sim.finish()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
