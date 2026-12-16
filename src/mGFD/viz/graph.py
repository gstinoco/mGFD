"""
mGFD.viz.graph - Visualization Utilities for Point-Cloud Solutions

Overview:
    Plotting and animation helpers to visualize approximate and reference solutions computed on a
    2D point cloud. Stationary plots show a single snapshot; transient plots show multiple time
    levels and can optionally generate an animation file.

Data conventions:
    Point clouds are passed as ``ndarray of float, shape (m, 2)`` or ``(m, 3)``.
    When ``save=True``, images or animations are written to disk (using ``ffmpeg``
    with a ``pillow`` GIF fallback); otherwise figures display interactively.

Public API:
    plot_stationary          3D surface plot of a stationary nodal solution.
    plot_transient           3D surface animation of a transient solution over time.
    plot_transient_steps     Save static 3D snapshots at evenly spaced time levels.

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
    December, 2026.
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
    Standardize the formatting, bounds, and camera angle of 3D Matplotlib axes.

    Parameters
    ----------
    ax : any
        3D Matplotlib axes object to format.
    angle_view : bool
        If ``True``, set a perspective view; if ``False``, set a top-down view.
    box_aspect : tuple of (float, float, float)
        Physical aspect ratio scaling for the axes box.
    x_bounds : list of float
        Two-element ``[x_min, x_max]`` physical bounds.
    y_bounds : list of float
        Two-element ``[y_min, y_max]`` physical bounds.
    z_bounds : list of float
        Two-element ``[z_min, z_max]`` physical bounds.
    z_label : str
        Label for the z-axis.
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
    Render a 3D surface plot using Delaunay triangles or a scatter fallback.

    Parameters
    ----------
    ax : any
        3D Matplotlib axes object to draw on.
    p : ndarray of float, shape (m, 2) or (m, 3)
        Point cloud coordinates ``[x, y]`` or ``[x, y, flag]``.
    data : ndarray of float, shape (m,)
        Scalar z-values (solution amplitude or error) at each node.
    triangles : ndarray of int32, shape (n_triangles, 3), or None
        Valid Delaunay simplices, or ``None`` for 3D scatter fallback.
    cmap : any
        Matplotlib colormap.
    vmin : float
        Minimum value for color scaling.
    vmax : float
        Maximum value for color scaling.

    Returns
    -------
    artist : any
        Created Matplotlib ``Poly3DCollection`` or ``PathCollection``.
    """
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
    """
    Compute color limits, 3D axis bounds, and boundary-aware triangulation.

    Parameters
    ----------
    p : ndarray of float, shape (m, 2) or (m, 3)
        Point cloud coordinates and optional boundary flags.
    u : ndarray of float, shape (m,) or (m, t)
        Stationary or transient nodal solution values.
    nom : str
        Optional path stem used to locate cached triangulations.

    Returns
    -------
    min_val : float
        Minimum value of ``u`` for color and z-axis scaling.
    max_val : float
        Maximum value of ``u`` (nudged by ``1e-6`` when constant).
    box_aspect : tuple of (float, float, float)
        3D axis aspect tuple ``(x_range, y_range, z_scale)``.
    x_bounds : list of float
        Two-element list ``[x_min, x_max]``.
    y_bounds : list of float
        Two-element list ``[y_min, y_max]``.
    triangles : ndarray of int32, shape (n_triangles, 3), or None
        Valid Delaunay simplices, or ``None`` if triangulation fails.
    """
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
    Generate both perspective and top views for a static snapshot.

    Parameters
    ----------
    render_func : callable
        Callback function to render the specific snapshot on a given axis.
    title : str
        Title for the figure.
    save_path : str, optional
        Base filename for the saved output (``None`` if interactive).
    show : bool, default=False
        If ``True``, call ``plt.show()`` after rendering.
    verbose : bool, default=True
        If ``True``, log confirmation of saved figures.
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
    """
    Render perspective and top-down 3D surface plots of a stationary solution.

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
        Render a single stationary plot view.

        Parameters
        ----------
        fig_obj : any
            Matplotlib figure object.
        ax1 : any
            The 3D axes object to draw on.
        angle_view : bool
            If True, sets a perspective view; if False, sets a top-down view.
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
    """
    Render or export a 3D animation of a transient PDE solution.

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
        Render a single animation frame.

        Parameters
        ----------
        fig_obj : any
            Matplotlib figure object.
        ax1 : any
            The 3D axes object to draw on.
        k : int
            Current time step index.
        angle_view : bool
            If True, sets a perspective view; if False, sets a top-down view.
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
            Initialize and save an animation for a specific camera view.

            Parameters
            ----------
            angle_view : bool
                If True, sets a perspective view; if False, sets a top-down view.
            view_name : str
                Name of the view for the title (e.g. 'Perspective').
            suffix : str
                Filename suffix for saving (e.g. '_top').
            verbose : bool
                If True, prints confirmation of saved animations.
            """
            # 1. Create figure and frame update callback
            fig, ax = plt.subplots(1, 1, subplot_kw={"projection": "3d"}, figsize=(10, 8))

            def update(frame: int) -> None:
                """
                Update the surface plot for a given animation frame.

                Parameters
                ----------
                frame : int
                    The current frame index to render.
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
            frames = np.arange(0, t, step)
            ani = FuncAnimation(fig, update, frames=frames, blit=False)  # type: ignore[arg-type]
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
    """
    Save static 3D surface snapshots at evenly spaced steps of a transient run.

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
        Render a specific snapshot step.

        Parameters
        ----------
        fig_obj : any
            Matplotlib figure object.
        ax1 : any
            The 3D axes object to draw on.
        k : int
            Current time step index.
        angle_view : bool
            If True, sets a perspective view; if False, sets a top-down view.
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
            Execute snapshot rendering at the fixed time step index ``k``.

            Parameters
            ----------
            fig : any
                Matplotlib figure object.
            ax : any
                The 3D axes object to draw on.
            angle_view : bool
                If True, sets a perspective view; if False, sets a top-down view.
            """
            draw_snapshot(fig, ax, int(k), angle_view)

        _generate_static_views(
            render_cb, f"{title} at t = {tin:1.3f} s", save_path=nok + "s", verbose=verbose
        )
