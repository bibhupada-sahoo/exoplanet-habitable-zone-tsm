"""
Habitable Zone & Transmission Spectroscopy Metric (TSM) Analyzer
Queries live confirmed exoplanet and host-star parameters from the NASA Exoplanet Archive,
computes Conservative & Optimistic Habitable Zone limits (Kopparapu et al., 2014),
and ranks rocky/sub-Neptune candidates using the Kempton et al. (2018) TSM.
"""

import io
import os
import requests
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


TAP_URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"

# Kopparapu et al. (2014, ApJL 787, L29) 1-Earth-mass HZ coefficients
# Format: (S_eff_sun, a, b, c, d)
HZ_COEFFS = {
    "recent_venus": (1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15),
    "runaway_greenhouse": (1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15),
    "maximum_greenhouse": (0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16),
    "early_mars": (0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16),
}


def fetch_nasa_exoplanet_data() -> pd.DataFrame:
    """Fetch confirmed exoplanets with complete stellar and orbital parameters."""
    adql_query = """
    SELECT
        pl_name, hostname, discoverymethod,
        pl_rade, pl_bmasse, pl_orbsmax, pl_orbper, pl_eqt,
        st_teff, st_rad, st_lum, sy_dist, sy_jmag
    FROM pscomppars
    WHERE pl_rade IS NOT NULL
      AND pl_orbsmax IS NOT NULL
      AND st_teff IS NOT NULL
      AND st_rad IS NOT NULL
      AND st_teff BETWEEN 2600 AND 7200
    """
    params = {"query": " ".join(adql_query.split()), "format": "csv"}
    print("Querying NASA Exoplanet Archive TAP service...")
    response = requests.get(TAP_URL, params=params, timeout=45)
    response.raise_for_status()
    df = pd.read_csv(io.StringIO(response.text))
    print(f"Retrieved {len(df)} confirmed exoplanets around FGKM host stars.")
    return df


def compute_seff(teff: np.ndarray, boundary: str) -> np.ndarray:
    """Compute effective incident flux threshold S_eff using Kopparapu et al. (2014)."""
    s0, a, b, c, d = HZ_COEFFS[boundary]
    t_star = teff - 5780.0
    return s0 + a * t_star + b * (t_star ** 2) + c * (t_star ** 3) + d * (t_star ** 4)


def compute_tsm(row: pd.Series) -> float:
    """
    Compute Kempton et al. (2018, PASP 130, 114401) Transmission Spectroscopy Metric.
    Returns NaN if mass, equilibrium temperature, or J-band magnitude is unavailable.
    """
    rp = row["pl_rade"]
    mp = row["pl_bmasse"]
    teq = row["pl_eqt"]
    rs = row["st_rad"]
    jmag = row["sy_jmag"]

    if pd.isna(rp) or pd.isna(mp) or pd.isna(teq) or pd.isna(rs) or pd.isna(jmag):
        return np.nan
    if mp <= 0 or rs <= 0:
        return np.nan

    if rp < 1.5:
        scale_factor = 0.190
    elif rp < 2.75:
        scale_factor = 1.26
    elif rp < 4.0:
        scale_factor = 1.28
    elif rp < 10.0:
        scale_factor = 1.15
    else:
        return np.nan

    return scale_factor * (rp ** 3 * teq) / (mp * (rs ** 2)) * (10.0 ** (-jmag / 5.0))


def classify_and_analyze(df: pd.DataFrame) -> pd.DataFrame:
    """Compute stellar luminosity, incident flux, HZ limits, planet regime, and TSM."""
    data = df.copy()

    # Use catalog log10(L/Lsun) where available; fallback to Stefan-Boltzmann law
    sb_lum = (data["st_rad"] ** 2) * ((data["st_teff"] / 5772.0) ** 4)
    catalog_lum = 10.0 ** data["st_lum"]
    data["lum_solar"] = np.where(data["st_lum"].notna(), catalog_lum, sb_lum)

    # Incident bolometric flux in Earth units (S / S_earth)
    data["insol_earth"] = data["lum_solar"] / (data["pl_orbsmax"] ** 2)

    # Kopparapu et al. (2014) Habitable Zone orbital boundaries (in AU)
    for key in HZ_COEFFS:
        seff = compute_seff(data["st_teff"].values, key)
        data[f"hz_{key}_au"] = np.sqrt(data["lum_solar"] / seff)

    # Habitable Zone membership flags
    in_conservative = (data["pl_orbsmax"] >= data["hz_runaway_greenhouse_au"]) & (
        data["pl_orbsmax"] <= data["hz_maximum_greenhouse_au"]
    )
    in_optimistic = (data["pl_orbsmax"] >= data["hz_recent_venus_au"]) & (
        data["pl_orbsmax"] <= data["hz_early_mars_au"]
    )

    data["hz_category"] = np.select(
        [in_conservative, in_optimistic],
        ["Conservative HZ", "Optimistic HZ"],
        default="Outside HZ",
    )

    # Fulton et al. (2017) radius-valley structural regime
    data["planet_regime"] = np.select(
        [
            data["pl_rade"] <= 1.6,
            (data["pl_rade"] > 1.6) & (data["pl_rade"] <= 2.5),
            (data["pl_rade"] > 2.5) & (data["pl_rade"] <= 6.0),
            data["pl_rade"] > 6.0,
        ],
        [
            "Rocky / Terrestrial (<=1.6 R_E)",
            "Sub-Neptune / Hycean (1.6-2.5 R_E)",
            "Neptune-like (2.5-6.0 R_E)",
            "Gas Giant (>6.0 R_E)",
        ],
        default="Unclassified",
    )

    data["tsm"] = data.apply(compute_tsm, axis=1)
    return data


def plot_habitable_zone_landscape(data: pd.DataFrame, output_path: str) -> None:
    """Plot incident stellar flux vs. host effective temperature with Kopparapu HZ limits."""
    fig, ax = plt.subplots(figsize=(10, 6.5), dpi=300)

    # Theoretical Kopparapu et al. (2014) curves
    teff_grid = np.linspace(2600, 7200, 300)
    s_rv = compute_seff(teff_grid, "recent_venus")
    s_rg = compute_seff(teff_grid, "runaway_greenhouse")
    s_mg = compute_seff(teff_grid, "maximum_greenhouse")
    s_em = compute_seff(teff_grid, "early_mars")

    ax.fill_betweenx(
        teff_grid, s_mg, s_rg, color="#2ca02c", alpha=0.22, label="Conservative HZ (Runaway–Max GH)"
    )
    ax.fill_betweenx(
        teff_grid, s_em, s_mg, color="#98df8a", alpha=0.18, label="Optimistic HZ (Recent Venus–Early Mars)"
    )
    ax.fill_betweenx(teff_grid, s_rg, s_rv, color="#98df8a", alpha=0.18)

    outside = data[data["hz_category"] == "Outside HZ"]
    hz_small = data[(data["hz_category"] != "Outside HZ") & (data["pl_rade"] <= 2.5)]
    hz_large = data[(data["hz_category"] != "Outside HZ") & (data["pl_rade"] > 2.5)]

    ax.scatter(
        outside["insol_earth"],
        outside["st_teff"],
        s=10,
        color="#8c969e",
        alpha=0.25,
        label="Outside Habitable Zone",
    )
    ax.scatter(
        hz_large["insol_earth"],
        hz_large["st_teff"],
        s=36,
        color="#1f77b4",
        alpha=0.75,
        edgecolors="white",
        linewidth=0.4,
        label="HZ Giant / Neptune (>2.5 R_E)",
    )
    ax.scatter(
        hz_small["insol_earth"],
        hz_small["st_teff"],
        s=55,
        color="#d62728",
        alpha=0.92,
        edgecolors="black",
        linewidth=0.5,
        zorder=5,
        label="HZ Rocky / Sub-Neptune (<=2.5 R_E)",
    )

    # Annotate top notable small HZ exoplanets
    notable = hz_small.sort_values("tsm", ascending=False).head(6)
    for _, row in notable.iterrows():
        ax.annotate(
            row["pl_name"],
            xy=(row["insol_earth"], row["st_teff"]),
            xytext=(6, 4),
            textcoords="offset points",
            fontsize=8,
            fontweight="bold",
            color="#111111",
        )

    ax.set_xscale("log")
    ax.set_xlim(100, 0.05)  # Higher flux on left, lower flux on right (standard HZ convention)
    ax.set_ylim(2550, 7250)
    ax.set_xlabel(r"Incident Stellar Bolometric Flux ($S / S_\oplus$)", fontsize=11)
    ax.set_ylabel(r"Host Star Effective Temperature $T_{\mathrm{eff}}$ (K)", fontsize=11)
    ax.set_title(
        "Exoplanet Habitable Zone Landscape (NASA Exoplanet Archive & Kopparapu et al. 2014)",
        fontsize=12,
        fontweight="bold",
    )
    ax.grid(True, which="both", linestyle="--", linewidth=0.5, alpha=0.4)
    ax.legend(loc="lower left", fontsize=8.5, framealpha=0.92)

    plt.tight_layout()
    plt.savefig(output_path)
    plt.close(fig)
    print(f"Saved Habitable Zone landscape plot -> {output_path}")


def plot_tsm_ranking(hz_df: pd.DataFrame, output_path: str) -> None:
    """Plot horizontal bar ranking of top transiting HZ candidates by TSM."""
    transiting_hz = hz_df[
        (hz_df["discoverymethod"] == "Transit")
        & (hz_df["pl_rade"] <= 2.5)
        & (hz_df["tsm"].notna())
    ].copy()

    top15 = transiting_hz.sort_values("tsm", ascending=False).head(15).iloc[::-1]

    fig, ax = plt.subplots(figsize=(9.5, 6), dpi=300)
    colors = [
        "#d62728" if r <= 1.6 else "#ff7f0e" for r in top15["pl_rade"]
    ]
    bars = ax.barh(top15["pl_name"], top15["tsm"], color=colors, edgecolor="black", linewidth=0.6)

    for bar, (_, row) in zip(bars, top15.iterrows()):
        ax.text(
            bar.get_width() + 0.8,
            bar.get_y() + bar.get_height() / 2,
            f"TSM={row['tsm']:.1f} | {row['pl_rade']:.2f} R_E | {row['sy_dist']:.1f} pc",
            va="center",
            fontsize=8,
        )

    ax.set_xlim(0, top15["tsm"].max() * 1.38)
    ax.set_xlabel("Transmission Spectroscopy Metric (Kempton et al. 2018)", fontsize=11)
    ax.set_title(
        "Top 15 Transiting Habitable-Zone Exoplanets for Atmospheric Spectroscopy",
        fontsize=11.5,
        fontweight="bold",
    )
    ax.grid(axis="x", linestyle="--", linewidth=0.5, alpha=0.5)

    # Custom legend for rocky vs sub-Neptune
    from matplotlib.patches import Patch
    legend_handles = [
        Patch(facecolor="#d62728", edgecolor="black", label=r"Rocky Candidate ($R_p \leq 1.6\,R_\oplus$)"),
        Patch(facecolor="#ff7f0e", edgecolor="black", label=r"Sub-Neptune / Hycean ($1.6 < R_p \leq 2.5\,R_\oplus$)"),
    ]
    ax.legend(handles=legend_handles, loc="lower right", fontsize=8.5)

    plt.tight_layout()
    plt.savefig(output_path)
    plt.close(fig)
    print(f"Saved TSM ranking plot -> {output_path}")


def main() -> None:
    os.makedirs("outputs", exist_ok=True)
    raw_df = fetch_nasa_exoplanet_data()
    analyzed_df = classify_and_analyze(raw_df)

    hz_candidates = analyzed_df[analyzed_df["hz_category"] != "Outside HZ"].copy()
    hz_candidates.sort_values(by=["tsm", "pl_rade"], ascending=[False, True], inplace=True)

    csv_path = os.path.join("outputs", "habitable_zone_candidates.csv")
    hz_candidates.to_csv(csv_path, index=False)
    print(f"Saved {len(hz_candidates)} Habitable Zone candidates -> {csv_path}")

    plot_habitable_zone_landscape(
        analyzed_df, os.path.join("outputs", "habitable_zone_landscape.png")
    )
    plot_tsm_ranking(
        hz_candidates, os.path.join("outputs", "tsm_spectroscopy_ranking.png")
    )

    print("\nTop 10 Transiting Small HZ Exoplanets by Transmission Spectroscopy Metric:")
    summary_cols = ["pl_name", "hz_category", "pl_rade", "insol_earth", "st_teff", "sy_dist", "tsm"]
    top_preview = hz_candidates[
        (hz_candidates["discoverymethod"] == "Transit") & (hz_candidates["pl_rade"] <= 2.5)
    ][summary_cols].head(10)
    print(top_preview.to_string(index=False))


if __name__ == "__main__":
    main()
