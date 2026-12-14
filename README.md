# MHD Natural Convection of Nanofluids in Corrugated Isosceles Triangular Enclosures

A **Fortran 90 + Python + Gnuplot** computational heat-transfer suite investigating steady two-dimensional laminar magnetohydrodynamic (MHD) natural convection of $\mathrm{Al}_2\mathrm{O}_3$–water nanofluids inside closed isosceles triangular enclosures with corrugated (wavy) heated bottom walls and uniform horizontal magnetic damping.

> **Published Peer-Reviewed Article:**  
> K. Mehrabi (2026), *"Coupled effects of boundary corrugation and Hartmann damping on nanofluid convection in isosceles triangular enclosures: a high-fidelity thermophysical analysis"*, **Journal of Thermal Analysis and Calorimetry**. DOI: [10.1007/s10973-026-16494-0](https://doi.org/10.1007/s10973-026-16494-0)

## Scientific Scope & Capabilities

* **High-Fidelity Thermophysical Comparison (`src/thermophysical_models.py`):** Compares classical single-phase **Maxwell–Brinkman** effective conductivity/viscosity correlations against the temperature- and nanoparticle-diameter-dependent **Khanafer–Vafai** experimental correlation framework for $\mathrm{Al}_2\mathrm{O}_3$–water suspensions ($\phi \in [0, 0.04]$, $d_p \in [13, 131]\,\mathrm{nm}$).
* **Body-Fitted Non-Orthogonal Coordinate Mapping (`src/grid_transform.py`):** Maps the corrugated isosceles triangular domain $y \in [y_b(x), y_t(x)]$ with sinusoidal bottom corrugation $y_b(x) = A \sin(2\pi \lambda x)$ onto the unit computational square $(\xi, \eta) \in [0, 1]^2$, computing exact Jacobian $J$ and metric tensors $(\alpha_m, \beta_m, \gamma_m)$.
* **2D MHD Natural Convection Solver (`fortran/mhd_triangular_solver.f90`):** Solves the transformed streamfunction–vorticity–temperature $(\psi, \omega, \theta)$ equations under a uniform horizontal magnetic field (Hartmann number $\mathrm{Ha}$), capturing the critical electromagnetic suppression regime ($\mathrm{Ha} \approx 50$) where Lorentz damping quenches boundary-layer geometric perturbations.
* **Automated Parametric Sweeps & Gnuplot Visualizations (`automation/`, `gnuplot/`):** Sweeps $(\mathrm{Ra}, \mathrm{Ha}, \phi, A, \lambda)$ across both thermophysical frameworks to output $\mathrm{Nu}_{\text{avg}}$ damping curves and isotherm/streamline fields.

## Repository Structure

```text
mhd-corrugated-nanofluid-masters/
├── README.md
├── THEORY.md
├── Makefile
├── LICENSE
├── requirements.txt
├── src/
│   ├── thermophysical_models.py         # Maxwell-Brinkman vs. Khanafer-Vafai Al2O3-water models
│   └── grid_transform.py                # Non-orthogonal body-fitted triangular wavy-wall mapping
├── fortran/
│   └── mhd_triangular_solver.f90        # Body-fitted 2D (psi, omega, theta) MHD solver + Nu_avg
├── automation/
│   └── run_ha_corrugation_sweep.py      # Python sweep across Ha=0..100, phi, amplitude A & wave lambda
└── gnuplot/
    └── plot_mhd_results.gp              # Nu_avg vs. Ha damping & isotherm contour scripts
```

## Quick Start (Ubuntu / Linux)

```bash
# 1. Install dependencies & compile Fortran 90 solver
sudo apt-get update && sudo apt-get install -y gfortran gnuplot
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
make

# 2. Compare Maxwell-Brinkman vs. Khanafer-Vafai thermophysical properties
python3 src/thermophysical_models.py --out results/thermophysical_comparison.csv

# 3. Verify body-fitted algebraic coordinate transformation & Jacobian positivity
python3 src/grid_transform.py --amplitude 0.06 --waves 3

# 4. Run a single MHD simulation (Ra=1e5, Ha=25, phi=0.04, A=0.06, lambda=3)
./build/mhd_triangular_solver 1.0e5 25.0 0.04 0.06 3.0 results/field_ha25.dat

# 5. Run full Hartmann & corrugation parametric sweep + Gnuplot charts
python3 automation/run_ha_corrugation_sweep.py --out-dir results/
gnuplot gnuplot/plot_mhd_results.gp
```

## Author

**Sina (Karim) Mehrabi** — MSc in Mechanical Engineering (Energy Conversion) · PhD Candidate in Fluid Mechanics (ETSIAE-UPM)  
ORCID: [0009-0000-2704-0465](https://orcid.org/0009-0000-2704-0465) · GitHub: [@karimmehrabi1990-dot](https://github.com/karimmehrabi1990-dot)
