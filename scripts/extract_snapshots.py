#!/usr/bin/env python3
"""
Extract 100 evenly-spaced snapshots from the second half of a GCNCMC trajectory.

This script takes the processed trajectory (with ghost molecules shifted out) and
extracts 100 snapshots from the second half, saving each as a numbered PDB file.

Usage:
    python extract_snapshots.py output_dir/protein_fragment_B0p50_20250930_143052/

    Or specify custom parameters:
    python extract_snapshots.py trajectory.dcd topology.pdb \
        --output-dir snapshots --n-snapshots 100 --fraction 0.5
"""

import argparse
import sys
from pathlib import Path
import numpy as np

try:
    import mdtraj
    MDTRAJ_AVAILABLE = True
except ImportError:
    MDTRAJ_AVAILABLE = False
    print("ERROR: MDTraj is required. Install with: conda install -c conda-forge mdtraj")
    sys.exit(1)


def extract_snapshots(trajectory_file, topology_file, output_dir,
                     n_snapshots=100, start_fraction=0.5, prefix="snapshot"):
    """
    Extract evenly-spaced snapshots from the second half of a trajectory.

    Parameters
    ----------
    trajectory_file : str
        Path to trajectory file (DCD)
    topology_file : str
        Path to topology file (PDB)
    output_dir : Path
        Directory to save snapshot PDB files
    n_snapshots : int
        Number of snapshots to extract (default: 100)
    start_fraction : float
        Fraction of trajectory to start from (default: 0.5 for second half)
    prefix : str
        Prefix for snapshot filenames (default: "snapshot")
    """
    print(f"Loading trajectory: {trajectory_file}")
    print(f"Loading topology: {topology_file}")

    # Load trajectory
    traj = mdtraj.load(trajectory_file, top=topology_file)
    total_frames = len(traj)

    print(f"\nTrajectory information:")
    print(f"  Total frames: {total_frames}")
    print(f"  Time per frame: {traj.timestep:.2f} ps")
    print(f"  Total time: {total_frames * traj.timestep:.2f} ps")

    # Calculate start frame (second half by default)
    start_frame = int(total_frames * start_fraction)
    end_frame = total_frames
    n_frames_to_sample = end_frame - start_frame

    print(f"\nExtracting snapshots:")
    print(f"  Start frame: {start_frame} ({start_frame * traj.timestep:.2f} ps)")
    print(f"  End frame: {end_frame} ({end_frame * traj.timestep:.2f} ps)")
    print(f"  Frames available: {n_frames_to_sample}")
    print(f"  Snapshots requested: {n_snapshots}")

    # Ensure we don't request more snapshots than frames available
    if n_snapshots > n_frames_to_sample:
        print(f"  WARNING: Only {n_frames_to_sample} frames available, will extract all")
        n_snapshots = n_frames_to_sample

    # Calculate frame indices to extract (evenly spaced)
    frame_indices = np.linspace(start_frame, end_frame - 1, n_snapshots, dtype=int)

    print(f"  Extracting {len(frame_indices)} snapshots...")
    print(f"  Frame spacing: every ~{(end_frame - start_frame) / n_snapshots:.1f} frames")

    # Create output directory
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Extract and save snapshots
    for i, frame_idx in enumerate(frame_indices, start=1):
        snapshot_file = output_dir / f"{prefix}_{i:04d}.pdb"

        # Extract single frame and save
        frame = traj[frame_idx]
        frame.save_pdb(str(snapshot_file))

        if i % 10 == 0 or i == len(frame_indices):
            print(f"    Saved {i}/{len(frame_indices)} snapshots...", end='\r')

    print(f"\n\nCompleted!")
    print(f"  Saved {len(frame_indices)} snapshots to: {output_dir}")
    print(f"  Files: {prefix}_0001.pdb to {prefix}_{len(frame_indices):04d}.pdb")

    # Print statistics
    times = frame_indices * traj.timestep
    print(f"\nSnapshot time range:")
    print(f"  First snapshot: {times[0]:.2f} ps (frame {frame_indices[0]})")
    print(f"  Last snapshot: {times[-1]:.2f} ps (frame {frame_indices[-1]})")
    print(f"  Time spacing: {(times[-1] - times[0]) / (len(times) - 1):.2f} ps")


def find_simulation_files(run_directory):
    """
    Find trajectory and topology files in a simulation run directory.

    Parameters
    ----------
    run_directory : Path
        Path to simulation output directory

    Returns
    -------
    trajectory_file : Path or None
        Path to processed trajectory DCD
    topology_file : Path or None
        Path to topology PDB
    """
    run_dir = Path(run_directory)

    # Look for processed trajectory
    traj_files = list(run_dir.glob("*_production.dcd"))
    if not traj_files:
        traj_files = list(run_dir.glob("*.dcd"))

    # Look for topology
    topo_files = list(run_dir.glob("system_with_ghosts.pdb"))
    if not topo_files:
        topo_files = list(run_dir.glob("*_final.pdb"))
    if not topo_files:
        topo_files = list(run_dir.glob("*.pdb"))

    trajectory_file = traj_files[0] if traj_files else None
    topology_file = topo_files[0] if topo_files else None

    return trajectory_file, topology_file


def main():
    parser = argparse.ArgumentParser(
        description="Extract evenly-spaced snapshots from second half of GCNCMC trajectory",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Examples:
  # Auto-detect files from run directory
  python extract_snapshots.py output/lysozyme_benzene_B0p50_20250930_143052/

  # Specify trajectory and topology explicitly
  python extract_snapshots.py trajectory.dcd topology.pdb

  # Custom number of snapshots and start point
  python extract_snapshots.py trajectory.dcd topology.pdb \
      --n-snapshots 200 --start-fraction 0.75

  # Extract from entire trajectory
  python extract_snapshots.py trajectory.dcd topology.pdb \
      --n-snapshots 100 --start-fraction 0.0
"""
    )

    parser.add_argument("trajectory", help="Trajectory DCD file or run directory")
    parser.add_argument("topology", nargs="?", help="Topology PDB file (optional if using run directory)")
    parser.add_argument("--output-dir", type=str, help="Output directory for snapshots (default: snapshots/)")
    parser.add_argument("--n-snapshots", type=int, default=100,
                       help="Number of snapshots to extract (default: 100)")
    parser.add_argument("--start-fraction", type=float, default=0.5,
                       help="Fraction of trajectory to start from (default: 0.5 for second half)")
    parser.add_argument("--prefix", type=str, default="snapshot",
                       help="Prefix for snapshot filenames (default: snapshot)")

    args = parser.parse_args()

    if not MDTRAJ_AVAILABLE:
        print("ERROR: MDTraj is required but not installed.")
        print("Install with: conda install -c conda-forge mdtraj")
        sys.exit(1)

    # Determine if first argument is a directory or trajectory file
    trajectory_path = Path(args.trajectory)

    if trajectory_path.is_dir():
        # Auto-detect files
        print(f"Searching for trajectory files in: {trajectory_path}")
        trajectory_file, topology_file = find_simulation_files(trajectory_path)

        if not trajectory_file:
            print("ERROR: Could not find trajectory file in directory")
            print("Expected: *_production.dcd or *.dcd")
            sys.exit(1)

        if not topology_file:
            print("ERROR: Could not find topology file in directory")
            print("Expected: system_with_ghosts.pdb or *_final.pdb or *.pdb")
            sys.exit(1)

        print(f"Found trajectory: {trajectory_file.name}")
        print(f"Found topology: {topology_file.name}")

        # Default output directory inside run directory
        if not args.output_dir:
            output_dir = trajectory_path / "snapshots"
        else:
            output_dir = Path(args.output_dir)

    else:
        # Explicit trajectory and topology files
        trajectory_file = trajectory_path

        if not args.topology:
            print("ERROR: Topology file required when specifying trajectory directly")
            print("Usage: python extract_snapshots.py trajectory.dcd topology.pdb")
            sys.exit(1)

        topology_file = Path(args.topology)

        if not args.output_dir:
            output_dir = Path("snapshots")
        else:
            output_dir = Path(args.output_dir)

    # Validate files exist
    if not trajectory_file.exists():
        print(f"ERROR: Trajectory file not found: {trajectory_file}")
        sys.exit(1)

    if not topology_file.exists():
        print(f"ERROR: Topology file not found: {topology_file}")
        sys.exit(1)

    # Extract snapshots
    try:
        extract_snapshots(
            str(trajectory_file),
            str(topology_file),
            output_dir,
            n_snapshots=args.n_snapshots,
            start_fraction=args.start_fraction,
            prefix=args.prefix
        )
    except Exception as e:
        print(f"\nERROR: Failed to extract snapshots: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()