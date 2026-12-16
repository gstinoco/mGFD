"""
mGFD.cloud_generator.cli - Command Line Interface

Overview:
    Provides the `mgfd-cloud` command-line interface exposing subcommands for generating
    point clouds from boundary contour CSV files and reducing existing point clouds.

Public API:
    handle_generate     Handler for the 'generate' subcommand.
    handle_reduce       Handler for the 'reduce' subcommand.
    main                Main entry point for the CLI.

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

import argparse
import logging
import os
import sys

import numpy as np

from mGFD.cloud_generator.generator import generate_cloud_natural, generate_cloud_regular
from mGFD.cloud_generator.reduction import reduce_points_by_region
from mGFD.cloud_generator.visualization import create_visualization

logger = logging.getLogger(__name__)


def handle_generate(args: argparse.Namespace) -> None:
    """
    Execute the ``generate`` CLI subcommand to build a natural or regular cloud from CSV.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed command-line arguments containing input/output paths and generator options.
    """
    # 1. Validate input contour path and log run parameters
    if not os.path.exists(args.input):
        logger.error(f"Error: Input file '{args.input}' not found.")
        sys.exit(1)

    if not args.quiet:
        logger.info("mGFD CloudGenerator - Generate")
        logger.info("==============================")
        logger.info(f"Input:    {args.input}")
        logger.info(f"Output:   {args.output}")
        logger.info(f"Method:   {args.method}")
        logger.info(f"Density:  {args.density}x")
        logger.info("Generating point cloud, please wait...")

    # 2. Dispatch to the selected generator and report summary statistics
    try:
        generator_fn = (
            generate_cloud_natural if args.method == "natural" else generate_cloud_regular
        )
        result = generator_fn(
            csv_file=args.input,
            output_file=args.output,
            inside_regions=args.inside_regions,
            density_multiplier=args.density,
            preserve_boundary=args.preserve_boundary,
        )

        if not args.quiet:
            logger.info("\nSuccess!")
            logger.info(f"Total points generated: {result.get('total_nodes', 'Unknown')}")
            logger.info(f"Regions generated:      {result.get('regions_generated', 'Unknown')}")
            v_png = result.get("visualization_file", "")
            v_svg = result.get("visualization_svg_file", "")
            logger.info(f"Visualizations saved to {v_png} and {v_svg}")

    except Exception as exc:
        logger.error(f"\nError generating cloud: {exc}")
        sys.exit(1)


def handle_reduce(args: argparse.Namespace) -> None:
    """
    Execute the ``reduce`` CLI subcommand to thin region 1 of an existing point cloud CSV.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed command-line arguments containing input/output paths and multiplier.
    """
    # 1. Validate input cloud path and log reduction parameters
    if not os.path.exists(args.input):
        logger.error(f"Error: Input file '{args.input}' not found.")
        sys.exit(1)

    if not args.quiet:
        logger.info("mGFD CloudGenerator - Reduce")
        logger.info("============================")
        logger.info(f"Input:      {args.input}")
        logger.info(f"Output:     {args.output}")
        logger.info(f"Multiplier: {args.multiplier}")
        logger.info("Reducing point cloud, please wait...")

    # 2. Run regional thinning and regenerate cloud preview figures
    try:
        result = reduce_points_by_region(
            input_csv=args.input,
            output_csv=args.output,
            multiplier=args.multiplier,
        )

        if result is not None:
            if not args.quiet:
                logger.info("\nSuccess!")
                logger.info(f"Total points after reduction: {len(result)}")

            points = np.array([(row["x"], row["y"]) for row in result])
            regions_list = [row.get("region", 1) for row in result]
            classifications = [row.get("classification", "interior") for row in result]
            output_base = os.path.splitext(args.output)[0]

            create_visualization(points, regions_list, output_base, classifications)
            if not args.quiet:
                logger.info(f"Visualizations saved to {output_base}.png and {output_base}.svg")
        else:
            logger.error("\nError: Failed to reduce cloud. Check logs for details.")
            sys.exit(1)

    except Exception as exc:
        logger.error(f"\nError reducing cloud: {exc}")
        sys.exit(1)


def main() -> None:
    """
    Configure the ``mgfd-cloud`` argument parser and dispatch ``generate`` or ``reduce``.
    """
    # 1. Configure logging and top-level CLI parser
    logging.basicConfig(level=logging.INFO, format="%(message)s")

    parser = argparse.ArgumentParser(
        description="mGFD CloudGenerator - Point cloud generation and reduction suite.",
    )
    parser.add_argument(
        "-q", "--quiet", action="store_true", help="Suppress non-error console output."
    )
    subparsers = parser.add_subparsers(dest="command", help="Available commands")
    subparsers.required = True

    # 2. Register the 'generate' subcommand and its options
    parser_gen = subparsers.add_parser(
        "generate", help="Generate a point cloud from boundary contours."
    )
    parser_gen.add_argument(
        "-i", "--input", required=True, help="Input CSV file containing the boundary contours."
    )
    parser_gen.add_argument(
        "-o", "--output", required=True, help="Output CSV file where the point cloud will be saved."
    )
    parser_gen.add_argument(
        "-m",
        "--method",
        choices=["natural", "regular"],
        default="natural",
        help="Point generation method: 'natural' (Poisson-Disk) or 'regular' (Grid-based).",
    )
    parser_gen.add_argument(
        "--inside-regions",
        action="store_true",
        help="If specified, generate points inside holes (islands) too.",
    )
    parser_gen.add_argument(
        "-d",
        "--density",
        type=float,
        default=1.0,
        help="Density multiplier. Higher value = denser cloud.",
    )
    parser_gen.add_argument(
        "--preserve-boundary",
        action="store_true",
        help="Preserve exact input boundary coordinates without resampling.",
    )
    parser_gen.set_defaults(func=handle_generate)

    # 3. Register the 'reduce' subcommand and its options
    parser_red = subparsers.add_parser("reduce", help="Reduce an existing point cloud density.")
    parser_red.add_argument(
        "-i", "--input", required=True, help="Input CSV file containing an existing point cloud."
    )
    parser_red.add_argument(
        "-o",
        "--output",
        required=True,
        help="Output CSV file where the reduced point cloud will be saved.",
    )
    parser_red.add_argument(
        "--multiplier",
        type=int,
        default=2,
        help="Reduction multiplier. 1 = ~50%% reduction. 2 = ~75%% reduction.",
    )
    parser_red.set_defaults(func=handle_reduce)

    # 4. Parse command-line arguments and invoke the selected handler
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
