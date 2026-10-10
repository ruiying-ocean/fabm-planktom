#!/usr/bin/env python3
"""Plot final-year mean surface fields from a PlankTOM TMM output."""

from __future__ import annotations

import argparse
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib as mpl
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr


PHYTOPLANKTON = ("dia_c", "mix_c", "coc_c", "pic_c", "pha_c", "fix_c")
ZOOPLANKTON = ("pro_c", "pte_c", "mes_c", "gel_c", "cru_c")
PHYTOPLANKTON_PFTS = (
    ("dia_c", "Diatoms"),
    ("mix_c", "Mixed phytoplankton"),
    ("coc_c", "Coccolithophores"),
    ("pic_c", "Picophytoplankton"),
    ("pha_c", "Phaeocystis"),
    ("fix_c", "Diazotrophs"),
)
HETEROTROPH_PFTS = (
    ("bacteria_bac", "Bacteria"),
    ("pro_c", "Protozooplankton"),
    ("pte_c", "Pteropods"),
    ("mes_c", "Mesozooplankton"),
    ("gel_c", "Gelatinous zooplankton"),
    ("cru_c", "Crustacean zooplankton"),
)
MOL_C_L_TO_MG_C_M3 = 12.011e6


def robust_norm(field: xr.DataArray, *, log: bool):
    values = np.asarray(field.values)
    values = values[np.isfinite(values) & (values > 0)]
    low, high = np.percentile(values, (2, 98))
    return mcolors.LogNorm(low, high) if log else mcolors.Normalize(0.0, high)


def plot_pfts(
    annual: xr.Dataset,
    pfts: tuple[tuple[str, str], ...],
    group: str,
    lon: np.ndarray,
    lat: np.ndarray,
    final_year: int,
    output: Path,
) -> None:
    projection = ccrs.Robinson(central_longitude=180)
    fig, axes = plt.subplots(
        2,
        3,
        figsize=(9, 5.4),
        subplot_kw={"projection": projection},
        constrained_layout=True,
    )
    norm = mcolors.LogNorm(1e-3, 1e2)
    for index, (axis, (name, title)) in enumerate(zip(axes.flat, pfts)):
        carbon = annual[name] * MOL_C_L_TO_MG_C_M3
        carbon = carbon.where(carbon.isnull() | (carbon > 0), norm.vmin)
        image = axis.pcolormesh(
            lon,
            lat,
            carbon,
            transform=ccrs.PlateCarree(),
            cmap="viridis",
            norm=norm,
            shading="auto",
            rasterized=True,
        )
        axis.add_feature(cfeature.LAND, facecolor="#e6e6e6", edgecolor="none", zorder=2)
        axis.coastlines(color="#555555", linewidth=0.35, zorder=3)
        axis.set_global()
        axis.set_title(title, pad=3)
        axis.text(
            0.01,
            0.99,
            chr(97 + index),
            transform=axis.transAxes,
            ha="left",
            va="top",
            fontsize=9,
            fontweight="bold",
            color="#222222",
            zorder=4,
        )
    colorbar = fig.colorbar(
        image,
        ax=axes,
        orientation="horizontal",
        pad=0.025,
        fraction=0.055,
        aspect=45,
        extend="both",
    )
    colorbar.set_label("mg C m$^{-3}$", labelpad=2)
    colorbar.ax.tick_params(length=2, pad=1, labelsize=6.5)
    fig.suptitle(
        f"UVic TMM PlankTOM — final-year mean surface {group} PFT biomass ({final_year})",
        fontsize=11,
        fontweight="semibold",
    )
    fig.savefig(output.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(output.with_suffix(".pdf"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", type=Path, help="output path without extension")
    parser.add_argument("--pfts", action="store_true", help="also plot individual PFT carbon")
    args = parser.parse_args()

    output = args.output or args.input.with_name("last_year_mean_surface")
    with xr.open_dataset(args.input) as dataset:
        if dataset.sizes["time"] < 12:
            raise ValueError("at least 12 monthly records are required")
        annual = dataset.isel(time=slice(-12, None), z=0).mean(dim="time")
        fields = (
            ("Surface chlorophyll", annual["total_chlorophyll"], "mg Chl m$^{-3}$", "YlGn", True),
            (
                "Phytoplankton carbon",
                sum(annual[name] for name in PHYTOPLANKTON) * MOL_C_L_TO_MG_C_M3,
                "mg C m$^{-3}$",
                "YlGnBu",
                True,
            ),
            (
                "Zooplankton carbon",
                sum(annual[name] for name in ZOOPLANKTON) * MOL_C_L_TO_MG_C_M3,
                "mg C m$^{-3}$",
                "YlOrBr",
                True,
            ),
            (
                "Bacterial carbon",
                annual["bacteria_bac"] * MOL_C_L_TO_MG_C_M3,
                "mg C m$^{-3}$",
                "PuBuGn",
                True,
            ),
            ("DIN", annual["din_n"] * 1e6, "$\\mu$mol N L$^{-1}$", "Blues", False),
            ("Phosphate", annual["po4_p"] * 1e6, "$\\mu$mol P L$^{-1}$", "Purples", True),
            ("Silicate", annual["sil_si"] * 1e6, "$\\mu$mol Si L$^{-1}$", "GnBu", False),
            ("Dissolved iron", annual["fer_fe"] * 1e9, "nmol Fe L$^{-1}$", "magma", True),
        )
        lon = dataset["lon"].values
        lat = dataset["lat"].values
        final_year = int(dataset.time.dt.year.isel(time=-1)) - 1

        mpl.rcParams.update(
            {
                "font.family": "sans-serif",
                "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                "font.size": 7,
                "axes.titleweight": "semibold",
                "axes.linewidth": 0.7,
                "pdf.fonttype": 42,
            }
        )
        projection = ccrs.Robinson(central_longitude=180)
        fig, axes = plt.subplots(
            2,
            4,
            figsize=(12, 5.8),
            subplot_kw={"projection": projection},
            constrained_layout=True,
        )
        for index, (axis, (title, field, unit, cmap, log)) in enumerate(
            zip(axes.flat, fields)
        ):
            positive = field.where(field > 0)
            image = axis.pcolormesh(
                lon,
                lat,
                positive,
                transform=ccrs.PlateCarree(),
                cmap=cmap,
                norm=robust_norm(positive, log=log),
                shading="auto",
                rasterized=True,
            )
            axis.add_feature(cfeature.LAND, facecolor="#e6e6e6", edgecolor="none", zorder=2)
            axis.coastlines(color="#555555", linewidth=0.35, zorder=3)
            axis.set_global()
            axis.set_title(title, pad=3)
            axis.text(
                0.01,
                0.99,
                chr(97 + index),
                transform=axis.transAxes,
                ha="left",
                va="top",
                fontsize=9,
                fontweight="bold",
                color="#222222",
                zorder=4,
            )
            colorbar = fig.colorbar(
                image,
                ax=axis,
                orientation="horizontal",
                pad=0.025,
                fraction=0.055,
                aspect=24,
                extend="both",
            )
            colorbar.set_label(unit, labelpad=2)
            colorbar.ax.tick_params(length=2, pad=1, labelsize=6.5)

        fig.suptitle(
            f"UVic TMM PlankTOM — final-year mean surface state ({final_year})",
            fontsize=11,
            fontweight="semibold",
        )
        output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output.with_suffix(".png"), dpi=300, bbox_inches="tight")
        fig.savefig(output.with_suffix(".pdf"), dpi=300, bbox_inches="tight")
        plt.close(fig)
        if args.pfts:
            for suffix, group, pfts in (
                ("_phyto_pfts", "phytoplankton", PHYTOPLANKTON_PFTS),
                ("_heterotroph_pfts", "heterotrophic", HETEROTROPH_PFTS),
            ):
                pft_output = output.with_name(output.name + suffix)
                plot_pfts(annual, pfts, group, lon, lat, final_year, pft_output)
                print(pft_output.with_suffix(".png"))
                print(pft_output.with_suffix(".pdf"))
    print(output.with_suffix(".png"))
    print(output.with_suffix(".pdf"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
