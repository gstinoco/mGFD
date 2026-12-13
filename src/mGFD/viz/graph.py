"""
Graph - Visualization utilities for point-cloud solutions

Overview:
    Plotting and animation helpers to visualize approximate and reference solutions computed on a
    2D point cloud. Stationary plots show a single snapshot; transient plots show multiple time
    levels and can optionally generate an animation file.

Notes:
    - These functions assume p is an (m, 2) array with columns [x, y].
    - When save=True, images are saved to disk; otherwise figures are displayed interactively.
    - The animation writer defaults to ffmpeg. If ffmpeg is not available, a pillow-based fallback
      writer is used (and the output may be saved as .gif depending on the filename).

Public API:
    plot_stationary          3D scatter: approximation vs. optional theoretical solution.
    plot_transient           3D scatter over time (interactive stepping or animation).
    plot_transient_steps     Save snapshots at ~3 time levels.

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
    May, 2024.
Last Modification:
    August, 2026.
"""

import logging
from typing import Any, Callable, List, Optional, Tuple, Union

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import animation
from matplotlib.animation import FuncAnimation

from mGFD.utils.core_utils import get_aspect_and_bounds, get_valid_triangulation

logger = logging.getLogger(__name__)


def _setup_3d_axes(
    ax: Any,
    angle_view: bool,
    box_aspect: Tuple[float, float, float],
    x_bounds: List[float],
    y_bounds: List[float],
    z_bounds: List[float],
    z_label: str,
) -> None:
    """
    _setup_3d_axes
    Helper function to standardize the formatting and limits of 3D axes in Matplotlib.

    Input:
        ax                          Any             The 3D axes object to format.
        angle_view                  bool            If True, sets a perspective view; if False, sets a top-down view.
        box_aspect                  Tuple           Physical aspect ratio scaling for the axes box.
        x_bounds                    List            [x_min, x_max] physical bounds.
        y_bounds                    List            [y_min, y_max] physical bounds.
        z_bounds                    List            [z_min, z_max] physical bounds.
        z_label                     str             Label for the Z-axis.
    """
    # 1. Appearance and labels
    ax.set_box_aspect(box_aspect)
    ax.xaxis.pane.fill = False
    ax.yaxis.pane.fill = False
    ax.zaxis.pane.fill = False
    ax.xaxis.pane.set_edgecolor("w")
    ax.yaxis.pane.set_edgecolor("w")
    ax.zaxis.pane.set_edgecolor("w")
    ax.grid(True, linestyle=":", alpha=0.6, color="gray")
    ax.set_xlabel("X", labelpad=10)
    ax.set_ylabel("Y", labelpad=10)

    # 2. Bounds
    ax.set_xlim(x_bounds)
    ax.set_ylim(y_bounds)
    ax.set_zlim(z_bounds)
    ax.autoscale(False)

    # 3. Camera angle
    if angle_view:
        ax.dist = 6.2
        ax.view_init(elev=20, azim=-45)
        ax.set_zlabel(z_label, labelpad=10)
    else:
        ax.dist = 5.2
        ax.set_zticks([])
        ax.view_init(elev=90, azim=270)


def _render_surface(
    ax: Any,
    p: Union[np.ndarray, Any],
    data: Union[np.ndarray, Any],
    triangles: Optional[Union[np.ndarray, Any]],
    cmap: Any,
    vmin: float,
    vmax: float,
) -> Any:
    """
    _render_surface
    Helper function to render a 3D surface plot using a valid Delaunay triangulation,
    or fallback to a 3D scatter plot if the triangulation is unavailable.

    Input:
        ax                          Any             The 3D axes object to draw on.
        p           m x 2           ndarray         Point cloud [x, y] coordinates.
        data        m               ndarray         Z-values (e.g., solution amplitude or error) at each point.
        triangles                   ndarray         Valid Delaunay simplices (or None for fallback).
        cmap                        Any             Matplotlib colormap.
        vmin                        float           Minimum value for color scaling.
        vmax                        float           Maximum value for color scaling.

    Output:
        artist                      Any             The created Matplotlib Poly3DCollection or PathCollection.
    """
    # 1. Rendering
    if triangles is not None:
        return ax.plot_trisurf(
            p[:, 0],
            p[:, 1],
            data,
            triangles=triangles,
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
            edgecolors="none",
            linewidth=0,
            antialiased=False,
        )
    else:
        return ax.scatter(p[:, 0], p[:, 1], zs=data, c=data, cmap=cmap, s=1, vmin=vmin, vmax=vmax)


def _prepare_plot_data(p: Union[np.ndarray, Any], u: Union[np.ndarray, Any], nom: str) -> Tuple[
    float,
    float,
    Tuple[float, float, float],
    List[float],
    List[float],
    Optional[Union[np.ndarray, Any]],
]:
    """Compute color limits, 3D axis bounds, and boundary-aware triangulation."""
    # 1. Calculate extrema
    min_val, max_val = float(u.min()), float(u.max())

    if min_val == max_val:
        max_val += 1e-6

    # 2. Fetch triangulation and bounds
    box_aspect, x_bounds, y_bounds = get_aspect_and_bounds(p)
    triangles = get_valid_triangulation(p, nom)

    return min_val, max_val, box_aspect, x_bounds, y_bounds, triangles


def _generate_static_views(
    render_func: Callable,
    title: str,
    save_path: Optional[str] = None,
    show: bool = False,
    verbose: bool = True,
) -> None:
    """
    _generate_static_views
    Helper to generate both perspective and top views for a static snapshot.

    Input:
        render_func                 Callable        Callback function to render the specific snapshot on a given axis.
        title                       str             Title for the figure.
        save_path                   str             Base filename for the saved output (None if interactive).
        show                        bool            If True, calls plt.show() after rendering.
        verbose                     bool            If True, prints confirmation of saved figures.
    """
    # 1. View definition
    views = [(True, "Perspective", ""), (False, "Top View", "_top")]

    # 2. View iteration
    for angle_view, view_name, suffix in views:
        fig, ax = plt.subplots(1, 1, subplot_kw={"projection": "3d"}, figsize=(10, 8))
        fig.suptitle(f"{title} ({view_name})", fontsize=16, fontweight="bold", y=0.95)
        render_func(fig, ax, angle_view)

        # 3. Save handling
        if save_path:
            plt.savefig(f"{save_path}{suffix}.png", bbox_inches="tight")

            if verbose:
                logger.info(f"\tSaved figure to {save_path}{suffix}.png")

            plt.close(fig)
        elif not show:
            plt.close(fig)

    # 4. Interactive display
    if show:
        plt.show()


def plot_stationary(
    p: Union[np.ndarray, Any],
    u: Union[np.ndarray, Any],
    save: bool = False,
    show: bool = True,
    nom: str = "",
    title: str = "Solution",
    verbose: bool = True,
) -> None:
    """Render perspective and top-down 3D surface plots of a stationary solution.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud coordinates and boundary flags.
    u : ndarray of float, shape (m,)
        Nodal solution values.
    save : bool, default=False
        Save PNG files to disk instead of opening an interactive window.
    show : bool, default=True
        Display the interactive Matplotlib window.
    nom : str, default=""
        Base filename stem used when ``save=True``.
    title : str, default="Solution"
        Figure title.
    verbose : bool, default=True
        Log progress messages.
    """
    if not save and not show:
        return

    # 1. Plot data preparation
    min_val, max_val, box_aspect, x_bounds, y_bounds, triangles = _prepare_plot_data(p, u, nom)

    # 2. Helper function definition
    def draw_plot(fig_obj: Any, ax1: Any, angle_view: bool = True) -> None:
        """
        draw_plot
        Helper function to render a single stationary plot.

        Input:
            fig_obj                 Any             Matplotlib figure object.
            ax1                     Any             The 3D axes object to draw on.
            angle_view              bool            If True, sets a perspective view; if False, sets a top-down view.
        """
        surf = _render_surface(
            ax1, p, u, triangles, matplotlib.colormaps["coolwarm"], min_val, max_val
        )
        _setup_3d_axes(
            ax1, angle_view, box_aspect, x_bounds, y_bounds, [min_val, max_val], "U(x, y)"
        )

        if not angle_view and not hasattr(fig_obj, "colorbar_added"):
            fig_obj.colorbar(surf, ax=ax1, fraction=0.046, pad=0.04)
            fig_obj.colorbar_added = True

    # 3. Render execution
    if save:
        _generate_static_views(draw_plot, title, save_path=nom, verbose=verbose)
    else:
        _generate_static_views(draw_plot, title, show=True, verbose=verbose)


def plot_transient(
    p: Union[np.ndarray, Any],
    u: Union[np.ndarray, Any],
    save: bool = False,
    show: bool = True,
    nom: str = "",
    title: str = "Solution",
    verbose: bool = True,
    t_span: Tuple[float, float] = (0.0, 1.0),
) -> None:
    """Render or export a 3D animation of a transient PDE solution.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud coordinates and boundary flags.
    u : ndarray of float, shape (m, t)
        Space-time solution matrix.
    save : bool, default=False
        Export MP4/GIF animation files to disk.
    show : bool, default=True
        Display the interactive Matplotlib window.
    nom : str, default=""
        Base filename stem used when ``save=True``.
    title : str, default="Solution"
        Animation title.
    verbose : bool, default=True
        Log progress messages.
    t_span : tuple of (float, float), default=(0.0, 1.0)
        Physical time interval displayed on each frame.
    """
    if not save and not show:
        return

    # 1. Variable initialization
    t = int(u.shape[1])
    step = max(1, t // 50)
    T = np.linspace(t_span[0], t_span[1], t)
    min_val, max_val, box_aspect, x_bounds, y_bounds, triangles = _prepare_plot_data(p, u, nom)

    # 2. Helper function definition
    def draw_frame(fig_obj: Any, ax1: Any, k: int, angle_view: bool = True) -> None:
        """
        draw_frame
        Helper function to render a single animation frame.

        Input:
            fig_obj                 Any             Matplotlib figure object.
            ax1                     Any             The 3D axes object to draw on.
            k                       int             Current time step index.
            angle_view              bool            If True, sets a perspective view; if False, sets a top-down view.
        """
        if not hasattr(fig_obj, "surf_artists"):
            s1 = _render_surface(
                ax1, p, u[:, k], triangles, matplotlib.colormaps["coolwarm"], min_val, max_val
            )
            fig_obj.surf_artists = {"s1": s1}
            _setup_3d_axes(
                ax1, angle_view, box_aspect, x_bounds, y_bounds, [min_val, max_val], "U(x, y)"
            )

            if not angle_view and not hasattr(fig_obj, "colorbar_added"):
                fig_obj.colorbar(s1, ax=ax1, fraction=0.046, pad=0.04)
                fig_obj.colorbar_added = True
        else:
            if triangles is not None:
                artist = fig_obj.surf_artists["s1"]
                z_data = u[:, k]
                verts = np.stack((p[triangles, 0], p[triangles, 1], z_data[triangles]), axis=-1)
                artist.set_verts(verts)
                artist.set_array(np.mean(z_data[triangles], axis=1))
            else:
                artist = fig_obj.surf_artists["s1"]
                z_data = u[:, k]
                artist._offsets3d = (p[:, 0], p[:, 1], z_data)
                artist.set_array(z_data)

    # 3. Render execution
    if save:

        def save_animation(
            angle_view: bool, view_name: str, suffix: str, verbose: bool = verbose
        ) -> None:
            """
            save_animation
            Helper function to initialize and save an animation for a specific view.

            Input:
                angle_view          bool            If True, sets a perspective view; if False, sets a top-down view.
                view_name           str             Name of the view for the title (e.g. 'Perspective').
                suffix              str             Filename suffix for saving (e.g. '_top').
                verbose             bool            If True, prints confirmation of saved animations.
            """
            # 1. Create figure and frame update callback
            fig, ax = plt.subplots(1, 1, subplot_kw={"projection": "3d"}, figsize=(10, 8))

            def update(frame: int) -> None:
                """
                update

                Updates the scatter plot colors for a given animation frame.

                Input:
                    frame                       int             The current frame index to render.

                Output:
                                                None
                """
                tin = float(T[frame])
                fig.suptitle(
                    f"{title} at t = {tin:1.3f} s ({view_name})",
                    fontsize=16,
                    fontweight="bold",
                    y=0.95,
                )
                draw_frame(fig, ax, frame, angle_view=angle_view)

            # 2. Initialize FuncAnimation and resolve filename
            ani = FuncAnimation(fig, update, frames=np.arange(0, t, step), blit=False)  # type: ignore[arg-type]
            out_nom = nom

            if suffix:
                out_nom = nom.replace(".mp4", f"{suffix}.mp4").replace(".gif", f"{suffix}.gif")
                if out_nom == nom:
                    out_nom = nom + suffix

            # 3. Check video writer availability (ffmpeg or pillow)
            if not animation.writers.is_available("ffmpeg"):
                try:
                    import imageio_ffmpeg

                    matplotlib.rcParams["animation.ffmpeg_path"] = imageio_ffmpeg.get_ffmpeg_exe()
                except ImportError:
                    pass

            if animation.writers.is_available("ffmpeg"):
                writer = "ffmpeg"
                save_nom = out_nom if out_nom.endswith(".mp4") else out_nom + ".mp4"
            else:
                writer = "pillow"
                save_nom = out_nom if out_nom.endswith(".gif") else out_nom + ".gif"

            # 4. Save animation file and cleanup figure
            ani.save(save_nom, writer=writer, fps=10)

            if verbose:
                logger.info(f"\tSaved animation to {save_nom}")

            plt.close(fig)

        save_animation(True, "Perspective", "", verbose=verbose)
        save_animation(False, "Top View", "_top", verbose=verbose)

    # 4. Interactive animation
    else:
        fig, ax1 = plt.subplots(1, 1, subplot_kw={"projection": "3d"}, figsize=(10, 8))
        fig_top, ax1_t = plt.subplots(1, 1, subplot_kw={"projection": "3d"}, figsize=(10, 8))

        for k in range(0, t, step):
            tin = float(T[k])
            fig.suptitle(
                f"{title} at t = {tin:1.3f} s (Perspective)", fontsize=16, fontweight="bold", y=0.95
            )
            fig_top.suptitle(
                f"{title} at t = {tin:1.3f} s (Top View)", fontsize=16, fontweight="bold", y=0.95
            )
            draw_frame(fig, ax1, k, angle_view=True)
            draw_frame(fig_top, ax1_t, k, angle_view=False)
            plt.pause(0.01)

        tin = float(T[-1])
        fig.suptitle(
            f"{title} at t = {tin:1.3f} s (Perspective)", fontsize=16, fontweight="bold", y=0.95
        )
        fig_top.suptitle(
            f"{title} at t = {tin:1.3f} s (Top View)", fontsize=16, fontweight="bold", y=0.95
        )
        draw_frame(fig, ax1, t - 1, angle_view=True)
        draw_frame(fig_top, ax1_t, t - 1, angle_view=False)
        plt.pause(0.1)
        plt.show()


def plot_transient_steps(
    p: Union[np.ndarray, Any],
    u: Union[np.ndarray, Any],
    nom: str,
    title: str = "Solution",
    verbose: bool = True,
    t_span: Tuple[float, float] = (0.0, 1.0),
) -> None:
    """Save static 3D surface snapshots at evenly spaced steps of a transient run.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud coordinates and boundary flags.
    u : ndarray of float, shape (m, t)
        Space-time solution matrix.
    nom : str
        Base filename stem for saved PNG snapshots.
    title : str, default="Solution"
        Figure title.
    verbose : bool, default=True
        Log saved figure paths.
    t_span : tuple of (float, float), default=(0.0, 1.0)
        Physical time interval.
    """
    # 1. Variable initialization
    t = int(u.shape[1])
    step = max(1, t // 3)
    T = np.linspace(t_span[0], t_span[1], t)
    min_val, max_val, box_aspect, x_bounds, y_bounds, triangles = _prepare_plot_data(p, u, nom)

    # 2. Helper function definition
    def draw_snapshot(fig_obj: Any, ax1: Any, k: int, angle_view: bool = True) -> None:
        """
        draw_snapshot
        Helper function to render a specific snapshot step.

        Input:
            fig_obj                 Any             Matplotlib figure object.
            ax1                     Any             The 3D axes object to draw on.
            k                       int             Current time step index.
            angle_view              bool            If True, sets a perspective view; if False, sets a top-down view.
        """
        surf = _render_surface(
            ax1, p, u[:, k], triangles, matplotlib.colormaps["coolwarm"], min_val, max_val
        )
        _setup_3d_axes(
            ax1, angle_view, box_aspect, x_bounds, y_bounds, [min_val, max_val], "U(x, y)"
        )
        if not angle_view and not hasattr(fig_obj, "colorbar_added"):
            fig_obj.colorbar(surf, ax=ax1, fraction=0.046, pad=0.04)
            fig_obj.colorbar_added = True

    # 3. Snapshot iteration
    for k in range(0, t + 1, step):
        if k >= t:
            k = int(t - 1)
        tin = float(T[k])
        nok = nom + "_" + str(format(T[k], ".2f"))

        def render_cb(fig: Any, ax: Any, angle_view: bool) -> None:
            """
            render_cb
            Callback function to execute the snapshot rendering with the fixed time step k.

            Input:
                fig                 Any             Matplotlib figure object.
                ax                  Any             The 3D axes object to draw on.
                angle_view          bool            If True, sets a perspective view; if False, sets a top-down view.
            """
            draw_snapshot(fig, ax, int(k), angle_view)

        _generate_static_views(
            render_cb, f"{title} at t = {tin:1.3f} s", save_path=nok + "s", verbose=verbose
        )
