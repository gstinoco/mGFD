"""
mGFD.cloud_generator.visualization - Point Cloud Visualization

Overview:
    Renders static PNG and SVG figures of generated point clouds, distinguishing
    boundary and interior nodes across multiple regions.

Public API:
    create_visualization    Plot and optionally save a generated point cloud.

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
    March, 2026.
Last Modification:
    December, 2026.
"""

from typing import List, Optional

import matplotlib.pyplot as plt
import numpy as np

_INTERIOR_COLORS = [
    (51 / 255, 153 / 255, 255 / 255),
    (77 / 255, 230 / 255, 77 / 255),
    (255 / 255, 179 / 255, 51 / 255),
    (204 / 255, 77 / 255, 255 / 255),
    (230 / 255, 153 / 255, 51 / 255),
    (255 / 255, 128 / 255, 204 / 255),
    (179 / 255, 179 / 255, 179 / 255),
]

_BOUNDARY_COLORS = [
    (204 / 255, 0 / 255, 0 / 255),
    (153 / 255, 0 / 255, 153 / 255),
    (0 / 255, 77 / 255, 204 / 255),
    (204 / 255, 153 / 255, 0 / 255),
    (0 / 255, 102 / 255, 0 / 255),
    (0 / 255, 153 / 255, 102 / 255),
    (51 / 255, 51 / 255, 51 / 255),
]


def create_visualization(
    points: np.ndarray,
    regions_list: List[int],
    output_base: str,
    classifications: Optional[List[str]] = None,
    save: bool = True,
    show: bool = False,
) -> bool:
    """
    Render PNG and SVG plots distinguishing boundary and interior nodes.

    Parameters
    ----------
    points : ndarray of float, shape (m, 2)
        Node coordinates ``[x, y]``.
    regions_list : list of int
        Region identifier for each node.
    output_base : str
        Output file prefix without extension.
    classifications : list of str, optional
        Per-node labels (``'boundary'`` or ``'interior'``).
    save : bool, default=True
        Write PNG and SVG images to disk.
    show : bool, default=False
        Display an interactive Matplotlib window.

    Returns
    -------
    bool
        ``True`` if rendering succeeds.
    """
    if not save and not show:
        return True

    try:
        # 1. Validate input arrays and initialize the Matplotlib canvas.
        if len(points) == 0:
            return False

        regions_arr = np.array(regions_list)
        if classifications:
            classifications_arr = np.array(classifications)
        else:
            classifications_arr = np.array(["interior"] * len(points))

        plt.figure(figsize=(10, 8))
        ax = plt.gca()
        ax.set_aspect("equal")
        ax.grid(True, linestyle=":", alpha=0.6)
        ax.set_xlabel("X Coordinate")
        ax.set_ylabel("Y Coordinate")

        # Rasterize dense scatter clouds in SVG output so axes/labels remain crisp vector
        # graphics while avoiding multi-megabyte XML marker bloat above 10,000 nodes.
        rasterize_pts = len(points) > 10_000

        # 2. Plot boundary nodes (outer and holes) above interior nodes per region.
        bnd_labels = np.isin(classifications_arr, ["boundary", "hole"])
        for region_id in sorted(set(regions_list)):
            region_mask = regions_arr == region_id
            boundary_mask = region_mask & bnd_labels
            if np.any(boundary_mask):
                boundary_pts = points[boundary_mask]
                color_idx = (region_id - 1) % len(_BOUNDARY_COLORS)
                ax.scatter(
                    boundary_pts[:, 0],
                    boundary_pts[:, 1],
                    c=[_BOUNDARY_COLORS[color_idx]],
                    s=8,
                    marker=".",
                    edgecolors="none",
                    label=f"{region_id} Boundary",
                    zorder=10,
                    rasterized=rasterize_pts,
                )

            interior_mask = region_mask & (~bnd_labels)
            if np.any(interior_mask):
                interior_pts = points[interior_mask]
                color_idx = (region_id - 1) % len(_INTERIOR_COLORS)
                ax.scatter(
                    interior_pts[:, 0],
                    interior_pts[:, 1],
                    c=[_INTERIOR_COLORS[color_idx]],
                    s=5,
                    marker=".",
                    alpha=0.8,
                    edgecolors="none",
                    label=f"{region_id} Interior",
                    zorder=5,
                    rasterized=rasterize_pts,
                )

        # 3. Configure title/legend and export PNG/SVG figures or show interactively.
        plt.title(f"Generated Point Cloud\n{len(points)} Total Nodes", fontsize=14)
        plt.legend(
            bbox_to_anchor=(1.05, 1),
            loc="upper left",
            borderaxespad=0.0,
            fontsize="small",
            markerscale=1.5,
        )

        if save:
            plt.savefig(f"{output_base}.png", format="png", bbox_inches="tight", dpi=300)
            plt.savefig(f"{output_base}.svg", format="svg", bbox_inches="tight")

        if show:
            plt.show()

        plt.close()
        return True

    except Exception:
        try:
            plt.close()
        except Exception:
            pass
        return False
