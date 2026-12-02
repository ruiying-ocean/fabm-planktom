#!/usr/bin/env python3
"""Sea-floor fraction per layer on a prepared TMM grid, from ETOPO 2022.

The fraction of cell (j, i) in layer k is the part of the cell's area whose
sea-floor depth (minus the ETOPO elevation) lies within [z_interface[k],
z_interface[k+1]); this is the field ``uea/iron_planktom`` takes as
``coastal_sediment_fraction``. Sea floor below the deepest wet layer of a column
is moved into that layer, and a wet column without any sea floor gets all of it
there.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import xarray as xr
from scipy.spatial import cKDTree

BAND = 600  # ETOPO rows per band, bounds the memory
LICENSE = "ETOPO 2022 is in the public domain (NOAA NCEI), doi:10.25921/fd45-gt74"


def unit_vectors(lat, lon) -> np.ndarray:
    lat, lon = np.radians(lat), np.radians(lon)
    return np.stack((np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)), axis=-1)


def edges_from_centres(centres: np.ndarray) -> np.ndarray:
    inner = 0.5 * (centres[:-1] + centres[1:])
    return np.concatenate(([2.0 * centres[0] - inner[0]], inner, [2.0 * centres[-1] - inner[-1]]))


class Accumulator:
    """Sea-floor and total area of ETOPO cells, summed per target cell and layer."""

    def __init__(self, lat_edges, lon_edges, interfaces, geo=None):
        self.lat_edges, self.lon_edges, self.interfaces = lat_edges, lon_edges, interfaces
        # geo = (geolat, geolon): true 2-D positions of every target cell, wet or dry
        self.tree = None if geo is None else cKDTree(unit_vectors(*geo).reshape(-1, 3))
        self.shape = (interfaces.size - 1, lat_edges.size - 1, lon_edges.size - 1)
        self.floor = np.zeros(self.shape)
        self.area = np.zeros(self.shape[1:])

    def add(self, elevation, lat, lon):
        """elevation (m, negative below sea level) has dimensions (lat, lon)."""
        nz, ny, nx = self.shape
        if self.tree is not None:
            return self.add_curvilinear(elevation, lat, lon)
        j = np.searchsorted(self.lat_edges, lat, side="right") - 1
        lon = (lon - self.lon_edges[0]) % 360.0 + self.lon_edges[0]
        i = np.searchsorted(self.lon_edges, lon, side="right") - 1
        inside_j, inside_i = (j >= 0) & (j < ny), (i >= 0) & (i < nx)
        elevation = elevation[inside_j][:, inside_i]
        j, i = j[inside_j], i[inside_i]
        weight = np.broadcast_to(np.cos(np.radians(lat[inside_j]))[:, None], elevation.shape)
        column = (j[:, None] * nx + i[None, :])
        self.area += np.bincount(column.ravel(), weight.ravel(), ny * nx).reshape(ny, nx)
        sea = elevation < 0.0
        layer = np.clip(np.searchsorted(self.interfaces, -elevation[sea], side="right") - 1, 0, nz - 1)
        index = layer * ny * nx + np.broadcast_to(column, elevation.shape)[sea]
        self.floor += np.bincount(index, weight[sea], nz * ny * nx).reshape(self.shape)

    def add_curvilinear(self, elevation, lat, lon):
        nz, ny, nx = self.shape
        glat, glon = np.meshgrid(lat, lon, indexing="ij")
        column = self.tree.query(unit_vectors(glat, glon).reshape(-1, 3))[1].reshape(elevation.shape)
        weight = np.broadcast_to(np.cos(np.radians(lat))[:, None], elevation.shape)
        self.area += np.bincount(column.ravel(), weight.ravel(), ny * nx).reshape(ny, nx)
        sea = elevation < 0.0
        layer = np.clip(np.searchsorted(self.interfaces, -elevation[sea], side="right") - 1, 0, nz - 1)
        index = layer * ny * nx + column[sea]
        self.floor += np.bincount(index, weight[sea], nz * ny * nx).reshape(self.shape)

    def fraction(self, wet_layers):
        nz = self.shape[0]
        fraction = self.floor / np.where(self.area > 0.0, self.area, 1.0)
        wet = wet_layers > 0
        below = np.arange(nz)[:, None, None] >= wet_layers[None]
        bottom = np.maximum(wet_layers - 1, 0)
        moved = (fraction * below).sum(axis=0)
        fraction[below] = 0.0
        jj, ii = np.nonzero(wet)
        fraction[bottom[wet], jj, ii] += moved[wet]
        fraction[:, ~wet] = 0.0
        bare = wet & (fraction.sum(axis=0) == 0.0)
        fraction[bottom[bare], *np.nonzero(bare)] = 1.0
        assert np.isfinite(fraction).all() and fraction.min() >= 0.0
        total = fraction.sum(axis=0)
        assert total.max() <= 1.0 + 1.0e-9, f"a column has more sea floor than area ({total.max()})"
        assert (total[wet] > 0.0).all(), "an ocean column is left without sea floor"
        return fraction


def self_check() -> None:
    """Half the cell at 50 m and half at 150 m gives half in each of two layers."""
    lat, lon = np.array([0.25, 0.75]), np.array([0.25, 0.75])
    elevation = np.array([[-50.0, -150.0], [-50.0, -150.0]])
    acc = Accumulator(np.array([0.0, 1.0]), np.array([0.0, 1.0]), np.array([0.0, 100.0, 200.0]))
    acc.add(elevation, lat, lon)
    assert np.allclose(acc.fraction(np.array([[2]]))[:, 0, 0], 0.5)
    # a one-layer column takes the deeper half too; a column without sea floor gets 1 at the bottom
    assert np.allclose(acc.fraction(np.array([[1]]))[:, 0, 0], [1.0, 0.0])
    land = Accumulator(np.array([0.0, 1.0]), np.array([0.0, 1.0]), np.array([0.0, 100.0, 200.0]))
    land.add(np.full((2, 2), 10.0), lat, lon)
    assert np.allclose(land.fraction(np.array([[2]]))[:, 0, 0], [0.0, 1.0])

    # curvilinear target: a tilted 1 degree grid with true positions
    jj, ii = np.meshgrid(np.arange(10.0), np.arange(10.0), indexing="ij")
    geo = (10.0 + jj + 0.3 * ii, 40.0 + ii - 0.3 * jj)
    src_lat, src_lon = np.arange(10.05, 25.0, 0.1), np.arange(32.05, 55.0, 0.1)
    inside = np.zeros((10, 10), bool)
    inside[3:7, 3:7] = True  # cells well inside the source area
    levels = np.array([0.0, 100.0, 200.0])
    for elevation, expected in ((10.0, [0.0, 1.0]), (-150.0, [0.0, 1.0]), (-50.0, [1.0, 0.0])):
        acc = Accumulator(np.linspace(0, 10, 11), np.linspace(0, 10, 11), levels, geo=geo)
        acc.add(np.full((src_lat.size, src_lon.size), elevation), src_lat, src_lon)
        fraction = acc.fraction(np.full((10, 10), 2))
        assert np.allclose(fraction[:, inside].T, expected), elevation


def main() -> int:
    if "--self-check" in sys.argv:  # run the built-in checks without data, then exit
        self_check()
        return 0
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("etopo", type=Path, help="ETOPO_2022_v1_60s_N90W180_surface.nc")
    parser.add_argument("--grid", type=Path, required=True, help="prepared grid.nc")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    self_check()

    with xr.open_dataset(args.grid) as grid:
        lon, lat = grid["lon"].values.astype(float), grid["lat"].values.astype(float)
        interfaces = grid["z_interface"].values.astype(float)
        wet_layers = grid["nwet"].values.astype(int)
        geo = (grid["geolat"].values.astype(float), grid["geolon"].values.astype(float)) if "geolat" in grid else None
    acc = Accumulator(np.clip(edges_from_centres(lat), -90.0, 90.0), edges_from_centres(lon), interfaces, geo)
    with xr.open_dataset(args.etopo) as etopo:
        for start in range(0, etopo.sizes["lat"], BAND):
            band = etopo.isel(lat=slice(start, start + BAND))
            acc.add(band["z"].values.astype(float), band["lat"].values.astype(float),
                    band["lon"].values.astype(float))
    fraction = acc.fraction(wet_layers)

    centres = 0.5 * (interfaces[:-1] + interfaces[1:])
    xr.Dataset(
        {"coastal_sediment_fraction": (("z", "y", "x"), fraction, {
            "units": "1",
            "long_name": "sea-floor area within the layer as a fraction of cell area",
        })},
        coords={
            "depth": ("z", centres, {"units": "m"}),
            "lat": ("y", lat, {"units": "degrees_north"}),
            "lon": ("x", lon, {"units": "degrees_east"}),
        },
        attrs={
            "source": f"z in {args.etopo.name} (ETOPO 2022, 60 arc-second surface elevation), "
                      "binned by tools/make_coastal_fraction_etopo.py",
            "license": LICENSE,
        },
    ).to_netcdf(args.output)
    total, wet = fraction.sum(axis=0), wet_layers > 0
    print(f"wrote {args.output}")
    print(f"ocean columns: {wet.sum()}; sea floor per column: mean {total[wet].mean():.3f}, "
          f"minimum {total[wet].min():.3f}, maximum {total[wet].max():.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
