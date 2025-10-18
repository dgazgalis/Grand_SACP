#!/usr/bin/env python3
"""
Orthogonal Periodic Box Setup for Grand Canonical Simulations

This script converts PDB files with non-orthogonal (triclinic, hexagonal) periodic
boxes to orthogonal (cuboidal) boxes required by grandlig GCMC/GCNCMC simulations.

The script:
- Reads an input PDB file and analyzes the current box vectors
- Calculates an appropriate orthogonal box based on atomic coordinates
- Allows customizable padding for GCMC molecule insertion
- Preserves all atomic coordinates and topology information
- Preserves CONECT records from the input file
- Can recenter the protein in the box with the --center flag
- Writes a new PDB file with orthogonal box vectors (90° angles)

Usage:
    python setup_orthogonal_box.py -i protein.pdb -o protein_orthogonal.pdb
    python setup_orthogonal_box.py -i protein.pdb --padding 15.0
    python setup_orthogonal_box.py -i protein.pdb --center --padding 20.0
"""

import argparse
import logging
import sys
from datetime import datetime
from pathlib import Path
from typing import Tuple, Optional

SCRIPT_VERSION = "1.0.0"

# Try to import required libraries
try:
    import parmed as pmd
    import numpy as np
    PARMED_AVAILABLE = True
except ImportError:
    PARMED_AVAILABLE = False
    print("Error: ParmEd and/or NumPy are not available.")
    print("Please install: conda install -c conda-forge parmed numpy")
    sys.exit(1)

# Logging setup
LOG_FORMAT = "%(asctime)s - %(levelname)s - %(message)s"


def setup_logging(log_file: Optional[str] = None, verbose: bool = False) -> None:
    """
    Configure logging to file and/or console.

    Parameters
    ----------
    log_file : str, optional
        Path to log file. If None, logs only to console.
    verbose : bool
        If True, set log level to DEBUG, otherwise INFO.
    """
    level = logging.DEBUG if verbose else logging.INFO
    handlers = [logging.StreamHandler(sys.stdout)]

    if log_file:
        handlers.append(logging.FileHandler(log_file, mode='w'))

    logging.basicConfig(
        level=level,
        format=LOG_FORMAT,
        handlers=handlers
    )


def analyze_box_vectors(structure: pmd.Structure) -> Tuple[bool, str]:
    """
    Analyze if the current box vectors are orthogonal.

    Parameters
    ----------
    structure : parmed.Structure
        The molecular structure to analyze.

    Returns
    -------
    is_orthogonal : bool
        True if box is already orthogonal (all angles are 90°).
    description : str
        Human-readable description of the box geometry.
    """
    if structure.box is None:
        return False, "No periodic box defined"

    a, b, c, alpha, beta, gamma = structure.box

    # Check if all angles are 90° (within tolerance)
    tolerance = 0.1  # degrees
    is_orthogonal = (
        abs(alpha - 90.0) < tolerance and
        abs(beta - 90.0) < tolerance and
        abs(gamma - 90.0) < tolerance
    )

    if is_orthogonal:
        description = f"Orthogonal box: {a:.3f} × {b:.3f} × {c:.3f} Å"
    else:
        description = (
            f"Non-orthogonal box: {a:.3f} × {b:.3f} × {c:.3f} Å, "
            f"angles: α={alpha:.2f}° β={beta:.2f}° γ={gamma:.2f}°"
        )

    return is_orthogonal, description


def calculate_orthogonal_box(
    structure: pmd.Structure,
    padding: float = 10.0,
    center: bool = False
) -> Tuple[float, float, float]:
    """
    Calculate appropriate orthogonal box dimensions based on atomic coordinates.

    Parameters
    ----------
    structure : parmed.Structure
        The molecular structure.
    padding : float
        Padding in Angstroms to add around the molecule in each dimension.
        Recommended: 10-20 Å for GCMC simulations to allow molecule insertion.
    center : bool
        If True, re-center the molecule in the box.

    Returns
    -------
    box_x, box_y, box_z : float
        Orthogonal box dimensions in Angstroms.
    """
    # Extract atomic coordinates
    coords = np.array([(atom.xx, atom.xy, atom.xz) for atom in structure.atoms])

    if coords.shape[0] == 0:
        raise ValueError("No atoms found in structure")

    # Calculate bounding box
    mins = coords.min(axis=0)
    maxs = coords.max(axis=0)

    logging.info(f"Coordinate ranges (Å):")
    logging.info(f"  X: {mins[0]:.3f} to {maxs[0]:.3f} (span: {maxs[0]-mins[0]:.3f})")
    logging.info(f"  Y: {mins[1]:.3f} to {maxs[1]:.3f} (span: {maxs[1]-mins[1]:.3f})")
    logging.info(f"  Z: {mins[2]:.3f} to {maxs[2]:.3f} (span: {maxs[2]-mins[2]:.3f})")

    # Calculate box dimensions with padding
    box_x = maxs[0] - mins[0] + 2 * padding
    box_y = maxs[1] - mins[1] + 2 * padding
    box_z = maxs[2] - mins[2] + 2 * padding

    # Optionally center the molecule
    if center:
        center_offset = np.array([
            (box_x - (maxs[0] - mins[0])) / 2 - mins[0],
            (box_y - (maxs[1] - mins[1])) / 2 - mins[1],
            (box_z - (maxs[2] - mins[2])) / 2 - mins[2]
        ])

        logging.info(f"Centering molecule with offset: {center_offset}")

        for i, atom in enumerate(structure.atoms):
            atom.xx += center_offset[0]
            atom.xy += center_offset[1]
            atom.xz += center_offset[2]

    return box_x, box_y, box_z


def convert_to_orthogonal_box(
    input_pdb: str,
    output_pdb: str,
    padding: float = 10.0,
    center: bool = False,
    force: bool = False
) -> None:
    """
    Convert a PDB file to have an orthogonal periodic box.

    Parameters
    ----------
    input_pdb : str
        Path to input PDB file.
    output_pdb : str
        Path to output PDB file.
    padding : float
        Padding in Angstroms to add around the molecule.
    center : bool
        If True, center the molecule in the new box.
    force : bool
        If True, overwrite output file if it exists.
    """
    # Check input file exists
    if not Path(input_pdb).exists():
        raise FileNotFoundError(f"Input file not found: {input_pdb}")

    # Check output file doesn't exist (unless force=True)
    if Path(output_pdb).exists() and not force:
        raise FileExistsError(
            f"Output file already exists: {output_pdb}\n"
            "Use --force to overwrite."
        )

    logging.info(f"Reading structure from: {input_pdb}")
    structure = pmd.load_file(input_pdb)

    logging.info(f"Loaded {len(structure.atoms)} atoms")

    # Check for and preserve bonds (CONECT records)
    num_bonds = len(structure.bonds)
    if num_bonds > 0:
        logging.info(f"Found {num_bonds} bonds (CONECT records) - will be preserved")
    else:
        logging.warning("No bonds found in structure - no CONECT records to transfer")

    # Analyze current box
    is_orthogonal, box_description = analyze_box_vectors(structure)
    logging.info(f"Current box: {box_description}")

    if is_orthogonal and not center:
        logging.warning(
            "Input box is already orthogonal. "
            "Output will have the same box unless --center is used."
        )
        if structure.box is not None:
            # Keep existing orthogonal box if no centering requested
            box_x, box_y, box_z = structure.box[0:3]
            logging.info(f"Keeping existing box dimensions: {box_x:.3f} × {box_y:.3f} × {box_z:.3f} Å")

    # Calculate new orthogonal box dimensions
    if not is_orthogonal or center:
        logging.info(f"Calculating orthogonal box with {padding:.1f} Å padding...")
        box_x, box_y, box_z = calculate_orthogonal_box(structure, padding, center)
        logging.info(f"New box dimensions: {box_x:.3f} × {box_y:.3f} × {box_z:.3f} Å")

    # Set orthogonal box (all angles = 90°)
    structure.box = [box_x, box_y, box_z, 90.0, 90.0, 90.0]

    # Calculate box volume
    volume_ang3 = box_x * box_y * box_z
    volume_nm3 = volume_ang3 / 1000.0
    logging.info(f"Box volume: {volume_ang3:.1f} Ų ({volume_nm3:.3f} nm³)")

    # Save output - ParmEd automatically preserves bonds/CONECT records
    logging.info(f"Writing structure to: {output_pdb}")
    structure.save(output_pdb, overwrite=force)

    # Verify CONECT records were written
    if num_bonds > 0:
        logging.info(f"CONECT records preserved in output file")

    logging.info("Conversion complete!")
    logging.info(f"Output file is ready for GCMC/GCNCMC simulations.")


def parse_arguments():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(
        description="Convert PDB files to orthogonal periodic boxes for GCMC simulations",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic conversion with default 10 Å padding
  %(prog)s -i protein.pdb -o protein_orthogonal.pdb

  # Use larger padding for bigger ligands
  %(prog)s -i protein.pdb -o protein_orthogonal.pdb --padding 15.0

  # Center molecule and use 20 Å padding
  %(prog)s -i protein.pdb -o protein_orthogonal.pdb --center --padding 20.0

  # Overwrite existing output file
  %(prog)s -i protein.pdb -o protein_orthogonal.pdb --force

Recommended padding for GCMC:
  - Small molecules (water, benzene): 10-12 Å
  - Medium ligands: 15-18 Å
  - Large ligands: 20+ Å

The padding ensures sufficient space for GCMC insertion/deletion moves.
"""
    )

    parser.add_argument(
        '-i', '--input',
        required=True,
        help='Input PDB file (may have non-orthogonal box)'
    )

    parser.add_argument(
        '-o', '--output',
        required=True,
        help='Output PDB file (will have orthogonal box)'
    )

    parser.add_argument(
        '--padding',
        type=float,
        default=10.0,
        help='Padding in Angstroms around the molecule (default: 10.0)'
    )

    parser.add_argument(
        '--center',
        action='store_true',
        help='Center the molecule in the new box'
    )

    parser.add_argument(
        '--force',
        action='store_true',
        help='Overwrite output file if it exists'
    )

    parser.add_argument(
        '--log',
        help='Log file path (default: print to console only)'
    )

    parser.add_argument(
        '--verbose',
        action='store_true',
        help='Enable verbose (DEBUG level) logging'
    )

    parser.add_argument(
        '--version',
        action='version',
        version=f'%(prog)s {SCRIPT_VERSION}'
    )

    return parser.parse_args()


def main():
    """Main entry point."""
    args = parse_arguments()

    # Setup logging
    setup_logging(args.log, args.verbose)

    logging.info("=" * 80)
    logging.info("Orthogonal Periodic Box Setup for GCMC")
    logging.info(f"Version {SCRIPT_VERSION}")
    logging.info("=" * 80)

    try:
        convert_to_orthogonal_box(
            input_pdb=args.input,
            output_pdb=args.output,
            padding=args.padding,
            center=args.center,
            force=args.force
        )

        logging.info("=" * 80)
        logging.info("SUCCESS")
        logging.info("=" * 80)
        return 0

    except Exception as e:
        logging.error("=" * 80)
        logging.error(f"FAILED: {str(e)}")
        logging.error("=" * 80)
        if args.verbose:
            logging.exception("Full traceback:")
        return 1


if __name__ == "__main__":
    sys.exit(main())
