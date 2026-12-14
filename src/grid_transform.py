"""Non-orthogonal algebraic body-fitted coordinate transformation for corrugated triangular enclosures."""

from __future__ import annotations

import argparse
import math
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class BodyFittedGrid:
    x: np.ndarray
    y: np.ndarray
    jacobian: np.ndarray
    alpha_m: np.ndarray
    beta_m: np.ndarray
    gamma_m: np.ndarray


def generate_corrugated_triangle_grid(
    n_xi: int = 81,
    n_eta: int = 41,
    aspect_height: float = 0.5,
    amplitude: float = 0.06,
    waves: float = 3.0,
    apex_eps: float = 0.015,
) -> BodyFittedGrid:
    """Map computational unit square (xi, eta) onto an isosceles triangle with wavy bottom wall."""
    xi = np.linspace(0.0, 1.0, n_xi)
    eta = np.linspace(0.0, 1.0, n_eta)
    xi_2d, eta_2d = np.meshgrid(xi, eta, indexing="ij")

    # Corrugated heated bottom wall (tapered smoothly near corners so y_b < y_t everywhere)
    envelope = np.sin(math.pi * xi_2d) ** 2
    y_bot = amplitude * envelope * np.sin(2.0 * math.pi * waves * xi_2d)

    # Symmetrically cooled inclined isosceles top walls with tiny corner regularization
    y_top = aspect_height * (1.0 - 2.0 * np.abs(xi_2d - 0.5)) + apex_eps

    x = xi_2d.copy()
    y = y_bot + eta_2d * (y_top - y_bot)

    dxi = 1.0 / (n_xi - 1)
    deta = 1.0 / (n_eta - 1)
    x_xi, x_eta = np.gradient(x, dxi, deta, edge_order=2)
    y_xi, y_eta = np.gradient(y, dxi, deta, edge_order=2)

    jac = x_xi * y_eta - x_eta * y_xi
    alpha_m = x_eta ** 2 + y_eta ** 2
    beta_m = x_xi * x_eta + y_xi * y_eta
    gamma_m = x_xi ** 2 + y_xi ** 2
    return BodyFittedGrid(x=x, y=y, jacobian=jac, alpha_m=alpha_m, beta_m=beta_m, gamma_m=gamma_m)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--amplitude", type=float, default=0.06)
    parser.add_argument("--waves", type=float, default=3.0)
    args = parser.parse_args()
    g = generate_corrugated_triangle_grid(amplitude=args.amplitude, waves=args.waves)
    print(f"Body-fitted grid {g.x.shape}: min(J)={g.jacobian.min():.5f}, max(J)={g.jacobian.max():.5f} (positive everywhere={bool(g.jacobian.min() > 0)})")
