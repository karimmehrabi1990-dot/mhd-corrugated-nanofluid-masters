"""Classical Maxwell-Brinkman vs. Khanafer-Vafai experimental Al2O3-water nanofluid properties."""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import List


# Base properties at T = 300 K (Water & Al2O3 nanoparticles)
WATER_BASE = {
    "rho": 997.1,       # kg/m^3
    "cp": 4179.0,       # J/(kg*K)
    "k": 0.613,         # W/(m*K)
    "mu": 8.91e-4,      # Pa*s
    "beta": 2.1e-4,     # 1/K
    "sigma": 0.05,      # S/m
}

AL2O3_BASE = {
    "rho": 3970.0,      # kg/m^3
    "cp": 765.0,        # J/(kg*K)
    "k": 40.0,          # W/(m*K)
    "beta": 0.85e-5,    # 1/K
    "sigma": 1.0e-10,   # S/m (dielectric ceramic)
}


@dataclass(frozen=True)
class NanofluidProperties:
    model: str
    phi: float
    temperature_k: float
    diameter_nm: float
    rho_ratio: float
    cp_vol_ratio: float
    beta_ratio: float
    mu_ratio: float
    k_ratio: float
    alpha_ratio: float
    sigma_ratio: float


def _mixture_bulk_ratios(phi: float):
    rho_nf = (1.0 - phi) * WATER_BASE["rho"] + phi * AL2O3_BASE["rho"]
    rhocp_f = WATER_BASE["rho"] * WATER_BASE["cp"]
    rhocp_nf = (1.0 - phi) * rhocp_f + phi * (AL2O3_BASE["rho"] * AL2O3_BASE["cp"])
    rhobeta_f = WATER_BASE["rho"] * WATER_BASE["beta"]
    rhobeta_nf = (1.0 - phi) * rhobeta_f + phi * (AL2O3_BASE["rho"] * AL2O3_BASE["beta"])
    # Maxwell electrical conductivity ratio
    s_ratio_p = AL2O3_BASE["sigma"] / WATER_BASE["sigma"]
    sigma_ratio = 1.0 + (3.0 * (s_ratio_p - 1.0) * phi) / ((s_ratio_p + 2.0) - (s_ratio_p - 1.0) * phi)
    return rho_nf / WATER_BASE["rho"], rhocp_nf / rhocp_f, (rhobeta_nf / rhobeta_f) / (rho_nf / WATER_BASE["rho"]), sigma_ratio


def maxwell_brinkman_properties(phi: float, temperature_k: float = 300.0, diameter_nm: float = 36.0) -> NanofluidProperties:
    """Classical temperature-independent Maxwell conductivity + Brinkman viscosity model."""
    rho_r, cp_r, beta_r, sig_r = _mixture_bulk_ratios(phi)
    mu_r = 1.0 / ((1.0 - phi) ** 2.5)
    kp, kf = AL2O3_BASE["k"], WATER_BASE["k"]
    k_r = (kp + 2.0 * kf - 2.0 * phi * (kf - kp)) / (kp + 2.0 * kf + phi * (kf - kp))
    return NanofluidProperties(
        model="Maxwell-Brinkman",
        phi=phi,
        temperature_k=temperature_k,
        diameter_nm=diameter_nm,
        rho_ratio=rho_r,
        cp_vol_ratio=cp_r,
        beta_ratio=beta_r,
        mu_ratio=mu_r,
        k_ratio=k_r,
        alpha_ratio=k_r / cp_r,
        sigma_ratio=sig_r,
    )


def khanafer_vafai_properties(phi: float, temperature_k: float = 310.0, diameter_nm: float = 36.0) -> NanofluidProperties:
    """Khanafer & Vafai (2011) experimental Al2O3-water correlation with explicit (T, d_p) sensitivity."""
    rho_r, cp_r, beta_r, sig_r = _mixture_bulk_ratios(phi)
    if phi <= 1e-12:
        return NanofluidProperties(
            model="Khanafer-Vafai",
            phi=0.0,
            temperature_k=temperature_k,
            diameter_nm=diameter_nm,
            rho_ratio=1.0,
            cp_vol_ratio=1.0,
            beta_ratio=1.0,
            mu_ratio=1.0,
            k_ratio=1.0,
            alpha_ratio=1.0,
            sigma_ratio=1.0,
        )

    t_c = max(20.0, min(70.0, temperature_k - 273.15))
    p = 100.0 * phi  # Khanafer & Vafai (2011) correlations use volume fraction in percent (1..9%)

    # Empirical effective viscosity [mPa*s] normalized against base water viscosity at T
    mu_water_t = 2.414e-5 * (10.0 ** (247.8 / (temperature_k - 140.0)))
    mu_eff_mpa_s = (
        -0.4491
        + 28.837 / t_c
        + 0.574 * p
        - 0.1634 * (p ** 2)
        + 23.053 * ((p ** 2) / (t_c ** 2))
        + 0.0132 * (p ** 3)
        - 2354.735 * (p / (t_c ** 3))
        + 23.498 * ((p ** 2) / (diameter_nm ** 2))
        - 3.0185 * ((p ** 3) / (diameter_nm ** 2))
    )
    mu_r = max(1.0 / ((1.0 - phi) ** 2.5), (mu_eff_mpa_s * 1e-3) / max(mu_water_t, 1e-6))

    # Empirical Al2O3-water effective thermal conductivity ratio (Khanafer & Vafai, IJHMT 2011)
    k_r = (
        0.9843
        + 0.398 * (p ** 0.7383) * ((1.0 / diameter_nm) ** 0.2246) * (mu_r ** 0.0235)
        - 3.9517 * (p / t_c)
        + 34.034 * ((p ** 2) / (t_c ** 3))
        + 32.509 * (p / (t_c ** 2))
    )
    k_r = max(1.0, k_r)

    return NanofluidProperties(
        model="Khanafer-Vafai",
        phi=phi,
        temperature_k=temperature_k,
        diameter_nm=diameter_nm,
        rho_ratio=rho_r,
        cp_vol_ratio=cp_r,
        beta_ratio=beta_r,
        mu_ratio=mu_r,
        k_ratio=k_r,
        alpha_ratio=k_r / cp_r,
        sigma_ratio=sig_r,
    )


def build_comparison_table(out_csv: Path | None = None) -> List[NanofluidProperties]:
    rows: List[NanofluidProperties] = []
    for phi in (0.0, 0.01, 0.02, 0.04):
        for temp_k in (300.0, 315.0, 330.0):
            rows.append(maxwell_brinkman_properties(phi, temp_k))
            rows.append(khanafer_vafai_properties(phi, temp_k, diameter_nm=36.0))
    if out_csv is not None:
        out_csv.parent.mkdir(parents=True, exist_ok=True)
        with out_csv.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(asdict(rows[0]).keys()))
            writer.writeheader()
            for r in rows:
                writer.writerow(asdict(r))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()
    table = build_comparison_table(args.out)
    for r in table:
        if r.phi == 0.04 and r.temperature_k == 315.0:
            print(f"{r.model:18s} | phi={r.phi:.2f} T={r.temperature_k:.0f}K | k_r={r.k_ratio:.4f} mu_r={r.mu_ratio:.4f} alpha_r={r.alpha_ratio:.4f}")
