#!/usr/bin/env python3
"""Regrid NEMO's sea-floor fraction (bathy.orca.nc) onto a UVic TMM grid.

NEMO PlankTOM releases iron from the sea floor in proportion to ``bathy``, the
part of each cell's area whose sea floor lies within that model level
(trcini_planktom.F90:258-366). ``uea/iron_planktom`` takes the same field as its
``coastal_sediment_fraction`` input. This script brings it from the ORCA2 grid
to the grid of a TMM configuration:

* horizontally, every target cell gets the area-weighted mean over its footprint
  of the nearest source column that has a sea floor, so that coastlines that
  differ between the two grids leave no ocean column without one;
* vertically, the sea floor of each source level is divided over the target
  layers in proportion to their overlap in depth;
* sea floor below the deepest wet layer of a target column is moved into that
  layer.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import h5py
import numpy as np
import xarray as xr
from scipy.spatial import cKDTree

SUBDIVISIONS = 6  # sampling points per target cell in each horizontal direction
RN_SEDFER = 1.0e-11  # mol L-1 m d-1, only for the summary printed at the end


def interfaces_from_centres(centres: np.ndarray) -> np.ndarray:
    # shortcut: interfaces halfway between level centres (within 10 m of ORCA2's
    # own); read them from a NEMO mesh file if the source grid is much coarser
    inner = 0.5 * (centres[:-1] + centres[1:])
    return np.concatenate(([0.0], inner, [2.0 * centres[-1] - inner[-1]]))


def vertical_weights(source: np.ndarray, target: np.ndarray) -> np.ndarray:
    """Part of each source level (columns) that lies within each target layer (rows)."""
    top = np.maximum(source[None, :-1], target[:-1, None])
    bottom = np.minimum(source[None, 1:], target[1:, None])
    return np.maximum(bottom - top, 0.0) / np.diff(source)[None, :]


def unit_vectors(lon: np.ndarray, lat: np.ndarray) -> np.ndarray:
    lon, lat = np.radians(lon), np.radians(lat)
    return np.stack((np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)), axis=-1)


def depth_factor(depth: np.ndarray) -> np.ndarray:
    """Decrease of the iron release with depth, as in uea/iron_planktom."""
    expide = np.minimum(8.0, (depth / 500.0) ** -1.5)
    return np.exp(-0.9543 + 0.7662 * np.log(expide) - 0.235 * np.log(expide) ** 2) / 0.6858


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="NEMO bathy.orca.nc")
    parser.add_argument("domain", type=Path, help="UVic TMM configuration directory")
    parser.add_argument("--output", type=Path, help="default: BiogeochemData/PlankTOM_BATHY_UVic.nc")
    args = parser.parse_args()
    output = args.output or args.domain / "BiogeochemData/PlankTOM_BATHY_UVic.nc"

    with xr.open_dataset(args.source, decode_times=False) as dataset:
        source = dataset["bathy"].values.astype(float).reshape((-1,) + dataset["bathy"].shape[-2:])
        source_lon = dataset["nav_lon"].values
        source_lat = dataset["nav_lat"].values
        source_interfaces = interfaces_from_centres(dataset["deptht"].values.astype(float))
    with h5py.File(args.domain / "grid.mat") as grid:
        lon = np.asarray(grid["x"]).ravel()
        lat = np.asarray(grid["y"]).ravel()
        wet_layers = np.asarray(grid["ideep"]).astype(int)  # per column
        thickness = np.asarray(grid["dznom"]).ravel()
        area = np.asarray(grid["da"])[0]
    interfaces = np.concatenate(([0.0], thickness.cumsum()))
    nz, (ny, nx) = thickness.size, wet_layers.shape
    assert (lat.size, lon.size) == (ny, nx), "grid.mat arrays are not ordered (z, y, x)"

    weights = vertical_weights(source_interfaces, interfaces)
    assert np.allclose(weights.sum(axis=0), 1.0), "target layers do not span the source levels"

    # Source columns that have a sea floor, with their profiles on the target layers
    has_floor = source.sum(axis=0) > 0.0
    profiles = weights @ source[:, has_floor]  # (nz, number of source columns)
    tree = cKDTree(unit_vectors(source_lon[has_floor], source_lat[has_floor]))

    # Sampling points within every target cell
    offsets = (np.arange(SUBDIVISIONS) + 0.5) / SUBDIVISIONS - 0.5
    sub_lat = lat[:, None] + offsets[None, :] * np.gradient(lat)[:, None]  # (ny, n)
    sub_lon = lon[:, None] + offsets[None, :] * np.gradient(lon)[:, None]  # (nx, n)
    points_lat = np.broadcast_to(sub_lat[:, None, :, None], (ny, nx, SUBDIVISIONS, SUBDIVISIONS))
    points_lon = np.broadcast_to(sub_lon[None, :, None, :], (ny, nx, SUBDIVISIONS, SUBDIVISIONS))
    wet = wet_layers > 0
    _, nearest = tree.query(unit_vectors(points_lon[wet], points_lat[wet]).reshape(-1, 3))
    nearest = nearest.reshape(-1, SUBDIVISIONS * SUBDIVISIONS)
    point_area = np.cos(np.radians(points_lat[wet])).reshape(nearest.shape)
    point_area /= point_area.sum(axis=1, keepdims=True)

    fraction = np.zeros((nz, ny, nx))
    columns = np.einsum("kcp,cp->kc", profiles[:, nearest], point_area)
    below = np.arange(nz)[:, None] >= wet_layers[wet][None, :]
    bottom = wet_layers[wet] - 1
    columns[bottom, np.arange(bottom.size)] += (columns * below).sum(axis=0)
    columns[below] = 0.0
    fraction[:, wet] = columns

    total = fraction.sum(axis=0)
    assert np.isfinite(fraction).all() and fraction.min() >= 0.0
    # the source is in single precision, hence the tolerance
    assert total.max() <= 1.0 + 1.0e-6, f"a column has more sea floor than area ({total.max()})"
    assert (total[wet] > 0.0).all(), "an ocean column is left without sea floor"

    centres = 0.5 * (interfaces[:-1] + interfaces[1:])
    xr.Dataset(
        {
            "coastal_sediment_fraction": (
                ("z", "y", "x"),
                fraction,
                {
                    "units": "1",
                    "long_name": "sea-floor area within the layer as a fraction of cell area",
                    "source": f"bathy in {args.source.name}, regridded by tools/make_coastal_fraction.py",
                },
            )
        },
        coords={
            "depth": ("z", centres, {"units": "m"}),
            "lat": ("y", lat, {"units": "degrees_north"}),
            "lon": ("x", lon, {"units": "degrees_east"}),
        },
    ).to_netcdf(output)

    release = RN_SEDFER * fraction * depth_factor(centres)[:, None, None] * area * 1000.0  # mol d-1
    shallow = fraction[interfaces[1:] <= 130.0].sum(axis=0)
    print(f"wrote {output}")
    print(f"ocean columns: {wet.sum()}; sea floor per column: mean {total[wet].mean():.3f}, minimum {total[wet].min():.3f}")
    print(f"sea floor above 130 m: {100.0 * (shallow * area).sum() / (total * area).sum():.1f} % of the total")
    print(f"iron release with rn_sedfer = {RN_SEDFER:g}: {release.sum() * 360.0:.3e} mol Fe per 360-day year")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
