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
import os                                                                                                                               # Operating system interfaces.
import sys                                                                                                                              # System exit codes.
import logging                                                                                                                          # Standard logging module.
import argparse                                                                                                                         # Command-line argument parsing.
import numpy as np                                                                                                                      # Core numerical operations.

from mGFD.cloud_generator.generator import generate_cloud_natural, generate_cloud_regular                                               # Cloud generation pipelines.
from mGFD.cloud_generator.reduction import reduce_points_by_region                                                                      # Regional point reduction.
from mGFD.cloud_generator.visualization import create_visualization                                                                     # Cloud visualization renderer.

logger = logging.getLogger(__name__)                                                                                                    # Module level logger.

def handle_generate(args: argparse.Namespace) -> None:                                                                                  # CLI generate subcommand handler.
    """
    handle_generate
    Execute the 'generate' subcommand to build a natural or regular point cloud from CSV.
    """
    if not os.path.exists(args.input):                                                                                                  # Validate input CSV path.
        logger.error(f"Error: Input file '{args.input}' not found.")                                                                    # Log missing input path.
        sys.exit(1)                                                                                                                     # Exit with failure status.

    if not args.quiet:                                                                                                                  # Emit progress summary.
        logger.info("mGFD CloudGenerator - Generate")                                                                                   # Header title.
        logger.info("==============================")                                                                                   # Header divider.
        logger.info(f"Input:    {args.input}")                                                                                          # Input path.
        logger.info(f"Output:   {args.output}")                                                                                         # Output path.
        logger.info(f"Method:   {args.method}")                                                                                         # Generation method.
        logger.info(f"Density:  {args.density}x")                                                                                       # Density multiplier.
        logger.info("Generating point cloud, please wait...")                                                                           # Status line.

    try:                                                                                                                                # Dispatch cloud generator.
        generator_fn = generate_cloud_natural if args.method == "natural" else generate_cloud_regular                                   # Select natural or regular engine.
        result       = generator_fn(                                                                                                    # Execute selected pipeline.
            csv_file=args.input,                                                                                                        # Input contour CSV.
            output_file=args.output,                                                                                                    # Output cloud CSV.
            inside_regions=args.inside_regions,                                                                                         # Subregion hole flag.
            density_multiplier=args.density,                                                                                            # Density multiplier.
            preserve_boundary=args.preserve_boundary,                                                                                   # Boundary preservation flag.
        )                                                                                                                               # End generation call.

        if not args.quiet:                                                                                                              # Log generation telemetry.
            logger.info("\nSuccess!")                                                                                                   # Success banner.
            logger.info(f"Total points generated: {result.get('total_nodes', 'Unknown')}")                                              # Node total.
            logger.info(f"Regions generated:      {result.get('regions_generated', 'Unknown')}")                                        # Region count.
            v_png = result.get("visualization_file", "")                                                                                # PNG figure path.
            v_svg = result.get("visualization_svg_file", "")                                                                            # SVG figure path.
            logger.info(f"Visualizations saved to {v_png} and {v_svg}")                                                                 # Visualization paths.

    except Exception as exc:                                                                                                            # Handle unexpected CLI failure.
        logger.error(f"\nError generating cloud: {exc}")                                                                                # Log error details.
        sys.exit(1)                                                                                                                     # Exit with failure status.

def handle_reduce(args: argparse.Namespace) -> None:                                                                                    # CLI reduce subcommand handler.
    """
    handle_reduce
    Execute the 'reduce' subcommand to thin region 1 of an existing point cloud CSV.
    """
    if not os.path.exists(args.input):                                                                                                  # Validate input CSV path.
        logger.error(f"Error: Input file '{args.input}' not found.")                                                                    # Log missing input path.
        sys.exit(1)                                                                                                                     # Exit with failure status.

    if not args.quiet:                                                                                                                  # Emit progress summary.
        logger.info("mGFD CloudGenerator - Reduce")                                                                                     # Header title.
        logger.info("============================")                                                                                     # Header divider.
        logger.info(f"Input:      {args.input}")                                                                                        # Input path.
        logger.info(f"Output:     {args.output}")                                                                                       # Output path.
        logger.info(f"Multiplier: {args.multiplier}")                                                                                   # Reduction passes.
        logger.info("Reducing point cloud, please wait...")                                                                             # Status line.

    try:                                                                                                                                # Execute cloud reduction.
        result = reduce_points_by_region(                                                                                               # Run regional reduction.
            input_csv=args.input,                                                                                                       # Source cloud CSV.
            output_csv=args.output,                                                                                                     # Destination CSV.
            multiplier=args.multiplier,                                                                                                 # Reduction pass count.
        )                                                                                                                               # End reduction call.

        if result is not None:                                                                                                          # Render reduced cloud plots.
            if not args.quiet:                                                                                                          # Emit completion summary.
                logger.info("\nSuccess!")                                                                                               # Success banner.
                logger.info(f"Total points after reduction: {len(result)}")                                                             # Remaining node total.

            points          = np.array([(row["x"], row["y"]) for row in result])                                                        # Extract coordinates array.
            regions_list    = [row.get("region", 1) for row in result]                                                                  # Extract region IDs.
            classifications = [row.get("classification", "interior") for row in result]                                                 # Extract node labels.
            output_base     = os.path.splitext(args.output)[0]                                                                          # Output image path prefix.

            create_visualization(points, regions_list, output_base, classifications)                                                    # Save PNG and SVG plots.
            if not args.quiet:                                                                                                          # Log saved visualization paths.
                logger.info(f"Visualizations saved to {output_base}.png and {output_base}.svg")                                         # Plot file paths.
        else:                                                                                                                           # Reduction returned failure.
            logger.error("\nError: Failed to reduce cloud. Check logs for details.")                                                    # Log failure message.
            sys.exit(1)                                                                                                                 # Exit with failure status.

    except Exception as exc:                                                                                                            # Handle unexpected CLI failure.
        logger.error(f"\nError reducing cloud: {exc}")                                                                                  # Log error details.
        sys.exit(1)                                                                                                                     # Exit with failure status.

def main() -> None:                                                                                                                     # Main CLI entry point.
    """
    main
    Configure the `mgfd-cloud` argument parser and dispatch 'generate' or 'reduce'.
    """
    logging.basicConfig(level=logging.INFO, format="%(message)s")                                                                       # Configure CLI log format.

    parser = argparse.ArgumentParser(                                                                                                   # Build root CLI parser.
        description="mGFD CloudGenerator - Point cloud generation and optimization suite.",                                             # Program description.
    )                                                                                                                                   # End parser creation.
    parser.add_argument("-q", "--quiet", action="store_true", help="Suppress non-error console output.")                                # Global quiet option.

    subparsers          = parser.add_subparsers(dest="command", help="Available commands")                                              # Register subcommands.
    subparsers.required = True                                                                                                          # Require explicit subcommand.

    parser_gen = subparsers.add_parser("generate", help="Generate a point cloud from boundary contours.")                               # Generate subcommand parser.
    parser_gen.add_argument("-i", "--input", required=True, help="Input CSV file containing the boundary contours.")                    # Input contour CSV flag.
    parser_gen.add_argument("-o", "--output", required=True, help="Output CSV file where the point cloud will be saved.")               # Output cloud CSV flag.
    parser_gen.add_argument(                                                                                                            # Method selector flag.
        "-m", "--method", choices=["natural", "regular"], default="natural",                                                            # Allowed generation methods.
        help="Point generation method: 'natural' (Poisson-Disk) or 'regular' (Grid-based).",                                            # Help description.
    )                                                                                                                                   # End method flag.
    parser_gen.add_argument(                                                                                                            # Interior regions flag.
        "--inside-regions", action="store_true",                                                                                        # Boolean switch.
        help="If specified, generate points inside holes (islands) too.",                                                               # Help description.
    )                                                                                                                                   # End interior flag.
    parser_gen.add_argument(                                                                                                            # Density multiplier flag.
        "-d", "--density", type=float, default=1.0,                                                                                     # Float multiplier.
        help="Density multiplier. Higher value = denser cloud.",                                                                        # Help description.
    )                                                                                                                                   # End density flag.
    parser_gen.add_argument(                                                                                                            # Boundary preservation flag.
        "--preserve-boundary", action="store_true",                                                                                     # Boolean switch.
        help="Preserve exact input boundary coordinates without resampling.",                                                           # Help description.
    )                                                                                                                                   # End preserve flag.
    parser_gen.set_defaults(func=handle_generate)                                                                                       # Bind generate handler.

    parser_red = subparsers.add_parser("reduce", help="Reduce an existing point cloud density.")                                        # Reduce subcommand parser.
    parser_red.add_argument("-i", "--input", required=True, help="Input CSV file containing an existing point cloud.")                  # Input cloud CSV flag.
    parser_red.add_argument("-o", "--output", required=True, help="Output CSV file where the reduced point cloud will be saved.")       # Output cloud CSV flag.
    parser_red.add_argument(                                                                                                            # Pass multiplier flag.
        "--multiplier", type=int, default=2,                                                                                            # Integer pass count.
        help="Reduction multiplier. 1 = ~50% reduction. 2 = ~75% reduction.",                                                           # Help description.
    )                                                                                                                                   # End multiplier flag.
    parser_red.set_defaults(func=handle_reduce)                                                                                         # Bind reduce handler.

    args = parser.parse_args()                                                                                                          # Parse CLI arguments.
    args.func(args)                                                                                                                     # Invoke subcommand handler.

if __name__ == "__main__":                                                                                                              # Direct script execution guard.
    main()                                                                                                                              # Launch CLI entry point.
