"""
tests.conftest - Pytest Configuration and Shared Test Helpers

Overview:
    Centralizes reusable synthetic point cloud generators, optional CUDA detection,
    and fixture paths shared across the mGFD test suite.

Public API:
    HAS_CUPY                    Boolean flag indicating CuPy + active CUDA device availability.
    NESS_CLOUD_PATH             Path to the bundled irregular Lake Ness point cloud fixture.
    generate_square_cloud       Build a regular or deterministically perturbed unit square cloud.
    generate_disk_cloud         Build a circular disk point cloud with unit outer boundary.

Credits:
    All the codes presented below were developed by:
        Dr. Gerardo Tinoco-Guerrero
        Dr. Francisco Javier Domínguez-Mota
        Dr. José Alberto Guzmán-Torres
        Universidad Michoacana de San Nicolás de Hidalgo
        gerardo.tinoco@umich.mx

    With the funding of:
        Secretary of Science, Humanities, Technology and Innovation, SECIHTI. México.
        Coordination of Scientific Research, CIC-UMSNH. México.
        Aula CIMNE-Morelia. México.
        SIIIA MATH: Soluciones de Ingeniería. México.

    Based on the theoretical concepts presented in:
        "mGFD: A meshless generalized finite difference method",
        Gerardo Tinoco-Guerrero, Francisco Javier Domínguez-Mota, José Alberto Guzmán-Torres,
        Gabriela Pedraza-Jiménez, José Gerardo Tinoco-Ruiz,
        Computers & Mathematics with Applications, Volume 195 (2025) 396-418.
        https://doi.org/10.1016/j.camwa.2025.07.034

Date:
    December, 2026.
Last Modification:
    December, 2026.
"""

from pathlib import Path

import numpy as np

try:
    import cupy as cp

    HAS_CUPY = bool(cp.cuda.is_available())
except Exception:
    HAS_CUPY = False

NESS_CLOUD_PATH = Path(__file__).parent / "fixtures" / "Ness_scale1_cloud.csv"


def generate_square_cloud(n: int = 11, jitter: float = 0.0, seed: int = 42) -> np.ndarray:
    """
    Build a unit square point cloud with optional deterministic interior perturbation.

    Parameters
    ----------
    n : int, optional
        Number of nodes per side of the square. Default is ``11``.
    jitter : float, optional
        Maximum interior jitter amplitude in units of spacing ``h``. Default is ``0.0``.
    seed : int, optional
        Deterministic RNG seed used when ``jitter > 0``. Default is ``42``.

    Returns
    -------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    """
    x = np.linspace(0.0, 1.0, n)
    y = np.linspace(0.0, 1.0, n)
    h = 1.0 / max(n - 1, 1)
    X, Y = np.meshgrid(x, y)
    X = X.flatten()
    Y = Y.flatten()
    boun = (X == 0.0) | (X == 1.0) | (Y == 0.0) | (Y == 1.0)
    flag = boun.astype(np.float64)

    if jitter > 0.0:
        rng = np.random.default_rng(seed)
        inner = ~boun
        X[inner] += rng.uniform(-jitter * h, jitter * h, size=int(np.sum(inner)))
        Y[inner] += rng.uniform(-jitter * h, jitter * h, size=int(np.sum(inner)))

    return np.column_stack([X, Y, flag])


def generate_disk_cloud(n_rad: int = 10, n_ang: int = 32) -> np.ndarray:
    """
    Build a circular unit disk point cloud with outer boundary at ``r = 1``.

    Parameters
    ----------
    n_rad : int, optional
        Number of concentric radial rings. Default is ``10``.
    n_ang : int, optional
        Number of angular nodes on the outer perimeter. Default is ``32``.

    Returns
    -------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    """
    points = [[0.0, 0.0, 0.0]]
    r_vals = np.linspace(0.15, 1.0, n_rad)
    for i, r in enumerate(r_vals):
        is_b = i == len(r_vals) - 1
        n_pts = max(6, int(np.round(n_ang * r)))
        angles = np.linspace(0.0, 2.0 * np.pi, n_pts, endpoint=False)
        for theta in angles:
            points.append(
                [float(r * np.cos(theta)), float(r * np.sin(theta)), 1.0 if is_b else 0.0]
            )
    return np.asarray(points, dtype=np.float64)
