#!/usr/bin/env python3
"""Make an observed initial state on a UVic TMM grid.

Nitrate, phosphate, silicate and oxygen come from the annual World Ocean Atlas
2018 fields; pre-industrial dissolved inorganic carbon and alkalinity come from
the GLODAPv2.2016b mapped climatology; dissolved iron comes from the
data-driven climatology of Huang, Tagliabue & Cassar (2022, Frontiers in Marine
Science), the start NEMO PlankTOM uses. Each field is averaged over the part of
every target cell for which there are data, weighted by area and thickness.
Ocean cells without any data take the value of the nearest cell that has some,
at the same level.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import h5py
import numpy as np
import xarray as xr
from scipy.spatial import cKDTree

# shortcut: one density for the conversion from per kilogram to per litre (it
# varies by about 1 %); use in-situ density if that matters
KILOGRAM_PER_LITRE = 1.025

# tracer in the model: (file, variable), relative to the WOA18 or GLODAP folder
WOA18 = {
    "din_n": ("woa18_all_n00_01.nc", "n_an"),
    "po4_p": ("woa18_all_p00_01.nc", "p_an"),
    "sil_si": ("woa18_all_i00_01.nc", "i_an"),
    "oxy_oxy": ("woa18_all_o00_01.nc", "o_an"),
}
GLODAP = {
    "dic_c": ("GLODAPv2.2016b.PI_TCO2.nc", "PI_TCO2"),
    "tal_tal": ("GLODAPv2.2016b.TAlk.nc", "TAlk"),
}


def overlap(target_edges: np.ndarray, source_edges: np.ndarray) -> np.ndarray:
    """Length that each source interval (columns) shares with each target interval (rows)."""
    low = np.maximum(source_edges[None, :-1], target_edges[:-1, None])
    high = np.minimum(source_edges[None, 1:], target_edges[1:, None])
    return np.maximum(high - low, 0.0)


def edges_from_centres(centres: np.ndarray, first: float | None = None) -> np.ndarray:
    inner = 0.5 * (centres[:-1] + centres[1:])
    start = 2.0 * centres[0] - inner[0] if first is None else first
    return np.concatenate(([start], inner, [2.0 * centres[-1] - inner[-1]]))


def regrid(values, depth, lat, lon, target_interfaces, target_lat_edges, target_lon_edges):
    """Mean of the available data within each target cell; NaN where there are none.

    values has dimensions (depth, lat, lon), on a regular grid with longitudes
    in ascending order between 0 and 360.
    """
    w_depth = overlap(target_interfaces, edges_from_centres(depth, first=0.0))
    # weight latitude bands by area: the difference in the sine of latitude
    w_lat = overlap(
        np.sin(np.radians(target_lat_edges)), np.sin(np.radians(edges_from_centres(lat)))
    )
    lon_edges = edges_from_centres(lon)
    w_lon = sum(
        overlap(target_lon_edges, lon_edges + shift) for shift in (-360.0, 0.0, 360.0)
    )
    def integrate(field: np.ndarray) -> np.ndarray:
        # one dimension at a time: a single einsum over all three is far slower
        field = np.einsum("Kk,kji->Kji", w_depth, field)
        field = np.einsum("Jj,Kji->KJi", w_lat, field)
        return np.einsum("Ii,KJi->KJI", w_lon, field)

    valid = np.isfinite(values)
    total = integrate(np.where(valid, values, 0.0))
    weight = integrate(valid.astype(float))
    return np.where(weight > 0.0, total / np.where(weight > 0.0, weight, 1.0), np.nan)


def fill_from_nearest(field: np.ndarray, wet: np.ndarray, lat: np.ndarray, lon: np.ndarray) -> int:
    """Give ocean cells without data the value of the nearest cell with data at that level."""
    lat2d, lon2d = np.meshgrid(np.radians(lat), np.radians(lon), indexing="ij")
    xyz = np.stack(
        (np.cos(lat2d) * np.cos(lon2d), np.cos(lat2d) * np.sin(lon2d), np.sin(lat2d)), axis=-1
    )
    count = 0
    for k in range(field.shape[0]):
        missing = wet[k] & np.isnan(field[k])
        known = wet[k] & np.isfinite(field[k])
        if not known.any():
            # nothing at this level anywhere: continue the level above
            field[k][missing] = field[k - 1][missing]
        elif missing.any():
            _, nearest = cKDTree(xyz[known]).query(xyz[missing])
            field[k][missing] = field[k][known][nearest]
        count += int(missing.sum())
    return count


def read(path: Path, variable: str):
    with xr.open_dataset(path, decode_times=False) as dataset:
        # Huang's own release names its variable dFe_RF and capitalises the coordinates
        if variable == "fe" and "dFe_RF" in dataset:
            variable = "dFe_RF"
        names = {"latitude": "lat", "longitude": "lon", "depth": "depth"}
        dataset = dataset.rename({n: names[n.lower()] for n in dataset.dims
                                  if n.lower() in names and n != names[n.lower()]})
        values = dataset[variable].values.astype(float)
        values = values.reshape(values.shape[-3:])
        depth_name = "depth" if "depth" in dataset.variables else "Depth"
        depth = dataset[depth_name].values.astype(float)
        lat = dataset["lat"].values.astype(float)
        # sorted, and without a repeated column such as 180 W = 180 E
        lon, order = np.unique(dataset["lon"].values.astype(float) % 360.0, return_index=True)
    return values[:, :, order], depth, lat, lon


def self_check() -> None:
    """A uniform field stays uniform, and gaps in the data do not bias the mean."""
    depth = np.array([0.0, 100.0, 1000.0])
    lat = np.arange(-89.5, 90.0)
    lon = np.arange(0.5, 360.0)
    values = np.full((3, lat.size, lon.size), 7.0)
    values[:, :, 100:200] = np.nan
    result = regrid(
        values, depth, lat, lon, np.array([0.0, 50.0, 1500.0]),
        np.linspace(-90.0, 90.0, 101), np.linspace(0.0, 360.0, 101),
    )
    assert np.allclose(result[np.isfinite(result)], 7.0) and np.isnan(result).any()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("woa18", type=Path, help="folder with the WOA18 annual files")
    parser.add_argument("glodap", type=Path, help="folder with the GLODAPv2.2016b mapped files")
    parser.add_argument("huang_fe", type=Path, help="Huang et al. (2022) dissolved iron, fe in nmol L-1")
    parser.add_argument("domain", type=Path, nargs="?", help="UVic TMM configuration directory")
    parser.add_argument("--grid", type=Path, help="prepared grid.nc, instead of a UVic directory")
    parser.add_argument("--output", type=Path, help="default: BiogeochemData/PlankTOM_INIT_UVic.nc")
    args = parser.parse_args()
    if (args.domain is None) == (args.grid is None):
        parser.error("give either the UVic domain directory or --grid, not both")
    if args.grid is not None and args.output is None:
        parser.error("--grid needs --output")
    output = args.output or args.domain / "BiogeochemData/PlankTOM_INIT_UVic.nc"
    self_check()

    if args.grid is not None:
        with xr.open_dataset(args.grid) as grid:
            lon, lat = grid["lon"].values.astype(float), grid["lat"].values.astype(float)
            interfaces = grid["z_interface"].values.astype(float)
            wet_layers = grid["nwet"].values.astype(int)
        thickness = np.diff(interfaces)
        # relative cell area on a sphere, only used to weight means
        area = np.diff(np.sin(np.radians(np.clip(edges_from_centres(lat), -90.0, 90.0))))[:, None] * np.diff(
            edges_from_centres(lon)
        )[None, :]
    else:
        with h5py.File(args.domain / "grid.mat") as grid:
            lon = np.asarray(grid["x"]).ravel()
            lat = np.asarray(grid["y"]).ravel()
            wet_layers = np.asarray(grid["ideep"]).astype(int)
            thickness = np.asarray(grid["dznom"]).ravel()
            area = np.asarray(grid["da"])[0]
        interfaces = np.concatenate(([0.0], thickness.cumsum()))
    wet = np.arange(thickness.size)[:, None, None] < wet_layers[None, :, :]
    volume = np.where(wet, thickness[:, None, None] * area[None, :, :], 0.0)
    lat_edges, lon_edges = edges_from_centres(lat), edges_from_centres(lon)

    # tracer: (file, variable, factor from the source unit to mol L-1, source unit)
    per_kg = KILOGRAM_PER_LITRE * 1.0e-6
    sources = {name: (args.woa18 / f, v, per_kg, "umol/kg") for name, (f, v) in WOA18.items()}
    sources |= {name: (args.glodap / f, v, per_kg, "umol/kg") for name, (f, v) in GLODAP.items()}
    sources["fer_fe"] = (args.huang_fe, "fe", 1.0e-9, "nmol/L")

    fields = {}
    for name, (path, variable, factor, unit) in sources.items():
        values, depth, source_lat, source_lon = read(path, variable)
        field = regrid(values, depth, source_lat, source_lon, interfaces, lat_edges, lon_edges)
        field[~wet] = np.nan
        filled = fill_from_nearest(field, wet, lat, lon)
        field = np.maximum(field, 0.0) * factor  # mol L-1
        assert np.isfinite(field[wet]).all(), f"{name}: ocean cells without a value"

        # mean of the source over its own grid, for comparison
        cell = np.cos(np.radians(source_lat))[None, :, None] * np.diff(
            edges_from_centres(depth, first=0.0)
        )[:, None, None] * np.ones_like(values)
        ok = np.isfinite(values)
        source_mean = (values[ok] * cell[ok]).sum() / cell[ok].sum()
        mean = (field * volume)[wet].sum() / volume.sum() / factor
        assert abs(mean / source_mean - 1.0) < 0.1, f"{name}: mean changed by regridding"
        print(
            f"{name:8s} from {path.name}: mean {mean:8.2f} {unit} (source {source_mean:8.2f}),"
            f" surface {field[0][wet[0]].min() / factor:7.2f} to {field[0][wet[0]].max() / factor:7.2f}"
            f" {unit}, {filled} of {wet.sum()} cells from a neighbour"
        )
        fields[name] = (
            ("z", "y", "x"),
            np.where(wet, field, 0.0),
            {"units": "mol L-1", "source": f"{variable} in {path.name}"},
        )

    xr.Dataset(
        fields,
        coords={
            "depth": ("z", 0.5 * (interfaces[:-1] + interfaces[1:]), {"units": "m"}),
            "lat": ("y", lat, {"units": "degrees_north"}),
            "lon": ("x", lon, {"units": "degrees_east"}),
        },
        attrs={
            "history": "made by tools/make_initial_state.py",
            "source": "WOA18 (n, p, i, o annual), GLODAPv2.2016b (PI_TCO2, TAlk), Huang et al. 2022 (fe)",
            "license": "WOA18: NOAA public domain; GLODAPv2.2016b: CC BY 4.0; Huang et al. 2022: see its data release",
        },
    ).to_netcdf(output)
    print(f"wrote {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
