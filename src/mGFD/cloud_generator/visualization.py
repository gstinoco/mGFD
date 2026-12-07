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
        SIIIA-MATH: Soluciones de Ingeniería. México.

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

## Library importation.
import numpy as np                                                                                                                      # Numerical arrays.
import matplotlib.pyplot as plt                                                                                                         # Matplotlib plotting interface.

from typing import List, Optional                                                                                                       # Type hinting.

_INTERIOR_COLORS = [                                                                                                                    # Interior node palette.
    (51 / 255, 153 / 255, 255 / 255),                                                                                                   # Light blue.
    (77 / 255, 230 / 255, 77 / 255),                                                                                                    # Bright green.
    (255 / 255, 179 / 255, 51 / 255),                                                                                                   # Bright orange.
    (204 / 255, 77 / 255, 255 / 255),                                                                                                   # Bright purple.
    (230 / 255, 153 / 255, 51 / 255),                                                                                                   # Golden brown.
    (255 / 255, 128 / 255, 204 / 255),                                                                                                  # Bright pink.
    (179 / 255, 179 / 255, 179 / 255),                                                                                                  # Light gray.
]                                                                                                                                       # End interior palette.

_BOUNDARY_COLORS = [                                                                                                                    # Boundary node palette.
    (204 / 255, 0 / 255, 0 / 255),                                                                                                      # Dark red.
    (153 / 255, 0 / 255, 153 / 255),                                                                                                    # Dark purple.
    (0 / 255, 77 / 255, 204 / 255),                                                                                                     # Dark blue.
    (204 / 255, 153 / 255, 0 / 255),                                                                                                    # Dark yellow.
    (0 / 255, 102 / 255, 0 / 255),                                                                                                      # Dark green.
    (0 / 255, 153 / 255, 102 / 255),                                                                                                    # Dark teal.
    (51 / 255, 51 / 255, 51 / 255),                                                                                                     # Dark gray.
]                                                                                                                                       # End boundary palette.

def create_visualization(points: np.ndarray, regions_list: List[int], output_base: str,                                                 # Point cloud visualization.
                         classifications: Optional[List[str]] = None, save: bool = True, show: bool = False) -> bool:                   # Plot cloud nodes and regions.
    """
    create_visualization
    Render PNG and SVG plots distinguishing boundary and interior nodes across regions.

    Input:
        points              m x 2 ndarray           Node coordinates [x, y].
        regions_list        List[int]               Region assignment per node.
        output_base         str                     Output path prefix without extension.
        classifications     Optional[List[str]]     Node labels ('boundary' or 'interior').
        save                bool                    Save PNG and SVG files to disk.
        show                bool                    Display interactive plot window.

    Output:
        success             bool                    True on success, False otherwise.
    """
    if not save and not show:                                                                                                           # Short-circuit headless no-op.
        return True                                                                                                                     # Return immediately without GUI.

    try:                                                                                                                                # Guard Matplotlib rendering.
        if len(points) == 0:                                                                                                            # Reject empty point array.
            return False                                                                                                                # Nothing to plot.

        regions_arr = np.array(regions_list)                                                                                            # Convert region IDs to array.
        if classifications:                                                                                                             # Use provided labels.
            classifications_arr = np.array(classifications)                                                                             # Label array.
        else:                                                                                                                           # Default to interior nodes.
            classifications_arr = np.array(["interior"] * len(points))                                                                  # Uniform interior array.

        plt.figure(figsize=(10, 8))                                                                                                     # Create figure canvas.
        ax = plt.gca()                                                                                                                  # Active axes handle.
        ax.set_aspect("equal")                                                                                                          # Preserve 1:1 geometric aspect.
        ax.grid(True, linestyle=":", alpha=0.6)                                                                                         # Enable light dotted grid.
        ax.set_xlabel("X Coordinate")                                                                                                   # X-axis label.
        ax.set_ylabel("Y Coordinate")                                                                                                   # Y-axis label.

        for region_id in sorted(set(regions_list)):                                                                                     # Plot nodes region by region.
            region_mask   = regions_arr == region_id                                                                                    # Current region mask.
            boundary_mask = region_mask & (classifications_arr == "boundary")                                                           # Boundary subset mask.
            if np.any(boundary_mask):                                                                                                   # Plot boundary scatter.
                boundary_pts = points[boundary_mask]                                                                                    # Extract boundary coords.
                color_idx    = (region_id - 1) % len(_BOUNDARY_COLORS)                                                                  # Region boundary color index.
                ax.scatter(boundary_pts[:, 0], boundary_pts[:, 1],                                                                      # Plot boundary points.
                           c=[_BOUNDARY_COLORS[color_idx]], s=8, marker=".",                                                            # Marker style and size.
                           edgecolors="none", label=f"{region_id} Boundary", zorder=10)                                                 # Legend label and z-order.

            interior_mask = region_mask & (classifications_arr != "boundary")                                                           # Interior subset mask.
            if np.any(interior_mask):                                                                                                   # Plot interior scatter.
                interior_pts = points[interior_mask]                                                                                    # Extract interior coords.
                color_idx    = (region_id - 1) % len(_INTERIOR_COLORS)                                                                  # Region interior color index.
                ax.scatter(interior_pts[:, 0], interior_pts[:, 1],                                                                      # Plot interior points.
                           c=[_INTERIOR_COLORS[color_idx]], s=5, marker=".",                                                            # Marker style and size.
                           alpha=0.8, edgecolors="none", label=f"{region_id} Interior", zorder=5)                                       # Transparency and z-order.

        plt.title(f"Generated Point Cloud\n{len(points)} Total Nodes", fontsize=14)                                                     # Set plot title.
        plt.legend(bbox_to_anchor=(1.05, 1), loc="upper left", borderaxespad=0.0, fontsize="small", markerscale=1.5)                    # Place external legend.

        if save:                                                                                                                        # Persist PNG and SVG outputs.
            plt.savefig(f"{output_base}.png", format="png", bbox_inches="tight", dpi=300)                                               # Write PNG image.
            plt.savefig(f"{output_base}.svg", format="svg", bbox_inches="tight")                                                        # Write SVG graphic.

        if show:                                                                                                                        # Display interactive figure.
            plt.show()                                                                                                                  # Show Matplotlib window.

        plt.close()                                                                                                                     # Release figure resources.
        return True                                                                                                                     # Indicate rendering success.

    except Exception:                                                                                                                   # Catch Matplotlib errors.
        try:                                                                                                                            # Attempt cleanup on failure.
            plt.close()                                                                                                                 # Close partial figure.
        except Exception:                                                                                                               # Ignore close errors.
            pass                                                                                                                        # No-op cleanup fallback.
        return False                                                                                                                    # Indicate rendering failure.
