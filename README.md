# Exoplanet Habitable Zone & Transmission Spectroscopy Metric (TSM) Catalog

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/bibhupada-sahoo/exoplanet-habitable-zone-tsm/blob/main/exoplanet_habitable_zone_tsm.ipynb)

An automated Python astrophysical pipeline that queries live confirmed exoplanet and host-star data from the **NASA Exoplanet Archive TAP API** (`pscomppars`), evaluates **Conservative** and **Optimistic Habitable Zone** boundaries using the 4th-order climate parameterization of **Kopparapu et al. (2014)**, and ranks small transiting exoplanets ($R_p \le 2.5\,R_\oplus$) for atmospheric characterization using the **Transmission Spectroscopy Metric (TSM)** of **Kempton et al. (2018)**.

## Scientific Methodology

1. **Habitable Zone Boundaries (Kopparapu et al., 2014, *ApJL* 787, L29):**
   Effective incident stellar flux thresholds $S_{\mathrm{eff}}(T_{\mathrm{eff}})$ are computed for *Recent Venus*, *Runaway Greenhouse*, *Maximum Greenhouse*, and *Early Mars* limits across FGKM host stars ($2600\,\mathrm{K} \le T_{\mathrm{eff}} \le 7200\,\mathrm{K}$).
2. **Radius-Valley Classification (Fulton et al., 2017):**
   Candidates are separated into rocky terrestrial planets ($R_p \le 1.6\,R_\oplus$) and sub-Neptune / Hycean candidates ($1.6 < R_p \le 2.5\,R_\oplus$).
3. **Atmospheric Follow-Up Prioritization (Kempton et al., 2018, *PASP* 130, 114401):**
   Computes the empirical Transmission Spectroscopy Metric ($\mathrm{TSM}$) using planetary radius, mass, equilibrium temperature, host stellar radius, and 2MASS $J$-band magnitude.

## Generated Outputs

### 1. Habitable Zone Incident-Flux Landscape
![Habitable Zone Landscape](outputs/habitable_zone_landscape.png)

### 2. Top Transiting Habitable-Zone Candidates by TSM
![TSM Spectroscopy Ranking](outputs/tsm_spectroscopy_ranking.png)

### 3. Top 5 High-Priority Targets Identified

| Rank | Planet Name | Planet Regime | Radius ($R_\oplus$) | Distance (pc) | TSM Score |
| :--- | :--- | :--- | :---: | :---: | :---: |
| **1** | **LHS 1140 b** | Sub-Neptune / Hycean | 1.73 | 15.0 | **67.3** |
| **2** | **TOI-7166 b** | Sub-Neptune / Hycean | 2.01 | 35.4 | **57.5** |
| **3** | **K2-18 b** | Sub-Neptune / Hycean | 2.37 | 38.0 | **35.3** |
| **4** | **TOI-2257 b** | Sub-Neptune / Hycean | 2.19 | 57.8 | **32.4** |
| **5** | **TOI-715 b** | **Top Rocky Candidate** | **1.55** | **42.4** | **27.5** |

## Quick Start

```bash
pip install -r requirements.txt
python main.py
