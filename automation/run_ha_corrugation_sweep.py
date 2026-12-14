"""Linux/Python parametric sweep over Hartmann number Ha, nanoparticle fraction phi, and wall corrugation."""

from __future__ import annotations

import argparse
import csv
import re
import subprocess
from pathlib import Path
from typing import Dict, List

_NUM_RE = re.compile(r"Nu_avg=\s*([-+0-9.E]+)\s+psi_max=\s*([-+0-9.E]+)")


def run_sweep(exe: Path, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    rows: List[Dict[str, float]] = []
    ra = 1.0e5
    for amp in (0.00, 0.06):
        for phi in (0.00, 0.04):
            for ha in (0.0, 20.0, 40.0, 50.0, 75.0, 100.0):
                field_out = str(out_dir / "field_ha50.dat") if (amp == 0.06 and phi == 0.04 and ha == 50.0) else ""
                cmd = [str(exe), f"{ra:.1e}", f"{ha:.1f}", f"{phi:.3f}", f"{amp:.3f}", "3.0"]
                if field_out:
                    cmd.append(field_out)
                proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
                m = _NUM_RE.search(proc.stdout)
                if not m:
                    raise RuntimeError(f"Could not parse solver output: {proc.stdout}")
                rows.append({
                    "Ra": ra,
                    "amplitude_A": amp,
                    "phi": phi,
                    "Ha": ha,
                    "Nu_avg": float(m.group(1)),
                    "psi_max": float(m.group(2)),
                })

    csv_path = out_dir / "mhd_ha_sweep.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["Ra", "amplitude_A", "phi", "Ha", "Nu_avg", "psi_max"])
        w.writeheader()
        w.writerows(rows)
    print(f"Completed {len(rows)} MHD triangular cavity runs -> {csv_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", type=Path, default=Path("build/mhd_triangular_solver"))
    parser.add_argument("--out-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    run_sweep(args.exe, args.out_dir)
