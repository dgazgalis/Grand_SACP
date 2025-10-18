#!/usr/bin/env python3
"""
OpenMM GCNCMC Sphere Sampler Script with Enhanced Checkpointing

This script performs grand canonical Monte Carlo (GCMC) and nonequilibrium candidate
Monte Carlo (GCNCMC) simulations using OpenMM and grandlig. It randomly inserts and
deletes fragment molecules within a SPHERICAL REGION at a custom Adams B value with
optional protein constraints.

Features:
- BAOAB integrator for efficient dynamics
- GCNCMC sphere sampler for fragment insertion/deletion in defined region
- Sphere center and radius control
- Custom Adams B value control
- Protein heavy atom constraints (zero mass or flat-bottom restraints)
- Comprehensive checkpoint and restart system
- JSON input/output for scheduler integration
- Automatic directory naming: protein_fragment_B{value}_{date}_{time}
"""

import argparse
import json
import logging
import os
import sys
import tempfile
import shutil
import stat
import math
from datetime import datetime
from typing import Dict, List, Optional, Tuple, Any
from pathlib import Path

# Script version for tracking and reproducibility
SCRIPT_VERSION = "1.0.0"

# Try to import required libraries
try:
    import openmm
    from openmm import app, unit, System
    from openmm.app import PDBFile, Simulation, DCDReporter, StateDataReporter, ForceField
    from openmm import CustomExternalForce
    from openmm.unit import *
    OPENMM_AVAILABLE = True
except ImportError:
    OPENMM_AVAILABLE = False
    print("Warning: OpenMM is not available. Please install it: conda install -c conda-forge openmm")

try:
    import openmmtools
    from openmmtools.integrators import BAOABIntegrator
    OPENMMTOOLS_AVAILABLE = True
except ImportError:
    OPENMMTOOLS_AVAILABLE = False
    print("Warning: OpenMMTools is not available. Please install it: conda install -c conda-forge openmmtools")

try:
    import grandlig as grand
    GRANDLIG_AVAILABLE = True
except ImportError:
    GRANDLIG_AVAILABLE = False
    print("Warning: grandlig is not available. Please install it: pip install .")

try:
    import numpy as np
    NUMPY_AVAILABLE = True
except ImportError:
    NUMPY_AVAILABLE = False
    print("Warning: NumPy is not available. Please install it: conda install -c conda-forge numpy")

# Configuration constants
DEFAULT_OUTPUT_DIR = "output"
LOG_FORMAT = "%(asctime)s - %(levelname)s - %(message)s"

# Default MD parameters
DEFAULT_TARGET_TEMP = 298.0  # Kelvin
DEFAULT_TIMESTEP = 2.0  # femtoseconds
DEFAULT_FRICTION_COEFF = 1.0  # ps^-1

# Default GCNCMC parameters
DEFAULT_ADAMS_B = 0.5
DEFAULT_SWITCHING_TIME = 1.0  # picoseconds
DEFAULT_N_PROP = 50
DEFAULT_N_GHOSTS = 50

# Default simulation length
DEFAULT_MD_STEPS_PER_MOVE = 5000
DEFAULT_N_MOVES = 1000
DEFAULT_EQUIL_TIME_NS = 2.0
DEFAULT_EQUIL_MOVES = 150

# Output frequency parameters
DEFAULT_LOG_FREQUENCY = 1000
DEFAULT_STATE_LOG_FREQUENCY = 1000
DEFAULT_CHECKPOINT_INTERVAL = 100  # Save checkpoint every 100 GCNCMC moves

# Protein constraint parameters
DEFAULT_FB_FORCE_CONSTANT = 10.0  # kcal/mol/A^2
DEFAULT_FB_RADIUS = 1.5  # Angstroms

# Sphere sampler parameters
DEFAULT_SPHERE_RADIUS = 5.0  # Angstroms
# Sphere center defaults to None (must be specified or auto-detected)

# Standard amino acid residue names
STANDARD_PROTEIN_RESNAMES = [
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS",
    "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP",
    "TYR", "VAL", "HIE", "HID", "HIP", "CYX", "ASH", "GLH", "LYN"
]

# Global logger
logger = logging.getLogger(__name__)


def setup_logging(log_level: str, log_file: Optional[str] = None) -> None:
    """Set up logging to both console and an optional file."""
    logger = logging.getLogger()
    logger.setLevel(getattr(logging, log_level.upper()))

    # Clear existing handlers
    for handler in logger.handlers[:]:
        logger.removeHandler(handler)

    # Console handler
    console_handler = logging.StreamHandler(sys.stdout)
    console_handler.setFormatter(logging.Formatter(LOG_FORMAT))
    logger.addHandler(console_handler)

    # File handler
    if log_file:
        file_handler = logging.FileHandler(log_file, mode='w')
        file_handler.setFormatter(logging.Formatter(LOG_FORMAT))
        logger.addHandler(file_handler)
        logger.info(f"Logging to file: {log_file}")


def get_protein_heavy_atoms(topology: app.Topology, protein_resnames: Optional[List[str]] = None) -> List[int]:
    """Get indices of protein heavy atoms from a topology."""
    if protein_resnames is None:
        protein_resnames = STANDARD_PROTEIN_RESNAMES

    protein_heavy_atoms = []
    for atom in topology.atoms():
        if atom.residue.name in protein_resnames and atom.element.symbol != "H":
            protein_heavy_atoms.append(atom.index)

    return protein_heavy_atoms


def apply_zero_mass_constraint(system: System, topology: app.Topology,
                               protein_resnames: Optional[List[str]] = None) -> Tuple[System, List[int]]:
    """Freeze protein heavy atoms by setting their masses to zero."""
    protein_heavy_atoms = get_protein_heavy_atoms(topology, protein_resnames)
    protein_heavy_atoms_set = set(protein_heavy_atoms)

    # Remove constraints involving protein heavy atoms
    # We need to collect indices first to avoid modifying while iterating
    constraints_to_remove = []
    for i in range(system.getNumConstraints()):
        particle1, particle2, distance = system.getConstraintParameters(i)
        if particle1 in protein_heavy_atoms_set or particle2 in protein_heavy_atoms_set:
            constraints_to_remove.append(i)

    # Remove constraints in reverse order to maintain indices
    for i in reversed(constraints_to_remove):
        system.removeConstraint(i)

    logger.info(f"Removed {len(constraints_to_remove)} constraints involving protein heavy atoms")

    # Set masses to zero
    for atom_idx in protein_heavy_atoms:
        system.setParticleMass(atom_idx, 0.0)

    logger.info(f"Applied zero-mass constraint to {len(protein_heavy_atoms)} protein heavy atoms")
    return system, protein_heavy_atoms


def apply_flat_bottom_restraints(system: System, topology: app.Topology,
                                 positions: Quantity, force_constant: float = 10.0,
                                 radius: float = 1.5, protein_resnames: Optional[List[str]] = None) -> Tuple[System, List[int], openmm.Force]:
    """Apply flat-bottom harmonic positional restraints to protein heavy atoms."""
    protein_heavy_atoms = get_protein_heavy_atoms(topology, protein_resnames)

    # Create flat-bottom harmonic restraint force
    restraint_force = CustomExternalForce(
        "step(r - r0) * 0.5 * k * (r - r0)^2; r = periodicdistance(x, y, z, x0, y0, z0)"
    )
    restraint_force.addPerParticleParameter("x0")
    restraint_force.addPerParticleParameter("y0")
    restraint_force.addPerParticleParameter("z0")
    restraint_force.addPerParticleParameter("k")
    restraint_force.addPerParticleParameter("r0")

    # Convert force constant from kcal/mol/A^2 to OpenMM units
    k_value = force_constant * kilocalories_per_mole / angstroms**2
    r0_value = radius * angstroms

    for atom_idx in protein_heavy_atoms:
        pos = positions[atom_idx]
        restraint_force.addParticle(
            atom_idx,
            [pos[0], pos[1], pos[2], k_value, r0_value]
        )

    system.addForce(restraint_force)
    
    logger.info(f"Applied flat-bottom restraints to {len(protein_heavy_atoms)} protein heavy atoms")
    logger.info(f"  Force constant: {force_constant} kcal/mol/A^2, Radius: {radius} A")
    
    return system, protein_heavy_atoms, restraint_force


def validate_inputs(protein_pdb: str, fragment_pdb: str, fragment_xml: str) -> bool:
    """Validate that required input files exist and are readable."""
    if not protein_pdb or not os.path.exists(protein_pdb) or not os.access(protein_pdb, os.R_OK):
        logger.error(f"Protein PDB file not found or not readable: {protein_pdb}")
        return False

    if not fragment_pdb or not os.path.exists(fragment_pdb) or not os.access(fragment_pdb, os.R_OK):
        logger.error(f"Fragment PDB file not found or not readable: {fragment_pdb}")
        return False

    if not fragment_xml or not os.path.exists(fragment_xml) or not os.access(fragment_xml, os.R_OK):
        logger.error(f"Fragment XML file not found or not readable: {fragment_xml}")
        return False

    return True


def create_run_directory(protein_name: str, fragment_name: str, adams_b: float, 
                        output_dir: str, no_run_directory: bool = False) -> Optional[Path]:
    """Create timestamped run directory with format: protein_fragment_B{value}_{date}_{time}"""
    if no_run_directory:
        return Path(output_dir)
    
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    b_value = f"B{adams_b:.2f}".replace(".", "p")  # B0.5 -> B0p5
    dir_name = f"{protein_name}_{fragment_name}_{b_value}_{timestamp}"

    run_dir = Path(output_dir) / dir_name
    run_dir.mkdir(parents=True, exist_ok=True)

    logger.info(f"Created run directory: {run_dir}")
    return run_dir


def setup_checkpoint_system(output_dir: Path, output_stem: str, 
                           checkpoint_interval: int, params: Dict[str, Any]) -> Dict[str, Any]:
    """Set up checkpoint directory and tracking."""
    checkpoint_dir = output_dir / "checkpoints"
    checkpoint_dir.mkdir(exist_ok=True)

    checkpoint_info = {
        'checkpoint_dir': checkpoint_dir,
        'output_stem': output_stem,
        'checkpoint_interval': checkpoint_interval,
        'last_checkpoint_move': 0,
        'params': params  # Store original parameters for restart
    }

    # Save initial restart info with parameters
    initial_restart_info = {
        'move': 0,
        'state_xml': '',
        'structure_pdb': '',
        'latest_state_xml': '',
        'latest_structure_pdb': '',
        'timestamp': datetime.now().isoformat(),
        'current_N': 0,
        'acceptance_rate': 0.0,
        'params': params
    }
    
    restart_info_file = checkpoint_dir / f"{output_stem}_restart_info.json"
    with open(restart_info_file, 'w') as f:
        json.dump(initial_restart_info, f, indent=2)
    
    logger.info(f"Checkpoint system initialized in: {checkpoint_dir}")
    return checkpoint_info


def save_checkpoint(simulation: Simulation, ncmc_mover: Any, move_num: int, 
                   checkpoint_info: Dict[str, Any]) -> None:
    """Save comprehensive checkpoint including restart info."""
    try:
        checkpoint_dir = checkpoint_info['checkpoint_dir']
        output_stem = checkpoint_info['output_stem']

        # Save state XML
        state_xml_file = checkpoint_dir / f"{output_stem}_move_{move_num}_state.xml"
        simulation.saveState(str(state_xml_file))

        # Save PDB structure
        structure_pdb_file = checkpoint_dir / f"{output_stem}_move_{move_num}_structure.pdb"
        state = simulation.context.getState(getPositions=True)
        with open(structure_pdb_file, 'w') as f:
            PDBFile.writeFile(simulation.topology, state.getPositions(), f, keepIds=True)

        # Also save as "latest"
        latest_state_xml = checkpoint_dir / f"{output_stem}_latest_state.xml"
        latest_structure_pdb = checkpoint_dir / f"{output_stem}_latest_structure.pdb"
        shutil.copy2(state_xml_file, latest_state_xml)
        shutil.copy2(structure_pdb_file, latest_structure_pdb)

        # Calculate acceptance rate
        n_accepted = ncmc_mover.tracked_variables.get('n_accepted', 0)
        n_moves = ncmc_mover.tracked_variables.get('n_moves', 1)
        acceptance_rate = n_accepted / max(1, n_moves)

        # Save restart info JSON
        restart_info = {
            'move': move_num,
            'state_xml': str(state_xml_file),
            'structure_pdb': str(structure_pdb_file),
            'latest_state_xml': str(latest_state_xml),
            'latest_structure_pdb': str(latest_structure_pdb),
            'timestamp': datetime.now().isoformat(),
            'current_N': ncmc_mover.N,
            'n_accepted': n_accepted,
            'n_moves': n_moves,
            'acceptance_rate': acceptance_rate,
            'params': checkpoint_info.get('params', {})
        }

        restart_info_file = checkpoint_dir / f"{output_stem}_restart_info.json"
        with open(restart_info_file, 'w') as f:
            json.dump(restart_info, f, indent=2)

        checkpoint_info['last_checkpoint_move'] = move_num
        logger.info(f"Checkpoint saved at move {move_num} (N={ncmc_mover.N}, acceptance={acceptance_rate:.2%})")

    except Exception as e:
        logger.error(f"Error saving checkpoint at move {move_num}: {e}")


def load_restart_state(restart_info_file: str) -> Optional[Dict[str, Any]]:
    """Load restart information from checkpoint."""
    try:
        with open(restart_info_file, 'r') as f:
            restart_info = json.load(f)

        # Validate files exist
        required_files = ['state_xml', 'structure_pdb']
        for key in required_files:
            file_path = restart_info.get(key)
            if file_path and not os.path.exists(file_path):
                logger.warning(f"Restart file not found: {file_path}, trying latest...")
                # Try latest files
                if key == 'state_xml':
                    file_path = restart_info.get('latest_state_xml')
                elif key == 'structure_pdb':
                    file_path = restart_info.get('latest_structure_pdb')
                
                if not file_path or not os.path.exists(file_path):
                    raise FileNotFoundError(f"Restart file not found: {key}")

        logger.info(f"Loaded restart info from move {restart_info['move']}")
        logger.info(f"Previous N: {restart_info.get('current_N', 'unknown')}")
        logger.info(f"Previous acceptance rate: {restart_info.get('acceptance_rate', 0):.2%}")
        
        return restart_info

    except Exception as e:
        logger.error(f"Error loading restart state: {e}")
        return None


def create_restart_script(restart_info_file: Path, output_dir: Path, script_name: str) -> Optional[str]:
    """Create a convenient restart script for continuing the simulation."""
    try:
        restart_script_content = f'''#!/usr/bin/env python3
"""
Auto-generated restart script for GCNCMC simulation.
Generated on: {datetime.now().isoformat()}
"""

import sys
from pathlib import Path

# Run the restart
restart_info = "{restart_info_file}"
script_path = Path(__file__).parent.parent / "{script_name}"

cmd = f"python {{script_path}} --restart {{restart_info}}"
print(f"Executing: {{cmd}}")
sys.exit(os.system(cmd))
'''
        
        restart_script_path = output_dir / "restart_simulation.py"
        with open(restart_script_path, 'w') as f:
            f.write(restart_script_content)
        
        # Make it executable
        os.chmod(restart_script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IROTH)
        
        logger.info(f"Created restart script: {restart_script_path}")
        return str(restart_script_path)
        
    except Exception as e:
        logger.error(f"Error creating restart script: {e}")
        return None


def _convert_value_for_json(value: Any) -> Any:
    """Recursively converts special objects to JSON-serializable types."""
    if isinstance(value, dict):
        return {k: _convert_value_for_json(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_convert_value_for_json(v) for v in value]
    if isinstance(value, set):
        return sorted(list(value))
    if hasattr(value, 'value_in_unit'):
        try:
            return value.value_in_unit(value.unit)
        except AttributeError:
            return str(value)
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, np.ndarray):
        return value.tolist()
    return value


def save_results_to_json(results: Dict[str, Any], output_file: str, 
                         run_options: Dict[str, Any] = None) -> None:
    """Save results to a JSON file."""
    try:
        results_json = _convert_value_for_json(results)
        
        output_data = {
            "metadata": {
                "timestamp": datetime.now().isoformat(),
                "script_version": SCRIPT_VERSION,
                "openmm_available": OPENMM_AVAILABLE,
                "grandlig_available": GRANDLIG_AVAILABLE,
                "numpy_available": NUMPY_AVAILABLE
            },
            "run_options": _convert_value_for_json(run_options or {}),
            "results": results_json,
            "summary": {
                "success": results_json.get("success", False),
                "total_moves": results_json.get("n_moves", 0),
                "accepted_moves": results_json.get("n_accepted", 0),
                "acceptance_rate": results_json.get("acceptance_rate", 0.0),
                "final_N": results_json.get("final_N", 0),
                "trajectory_file": results_json.get("trajectory_file"),
                "checkpoint_dir": results_json.get("checkpoint_dir"),
            }
        }

        os.makedirs(os.path.dirname(output_file), exist_ok=True)
        with open(output_file, 'w') as f:
            json.dump(output_data, f, indent=2, sort_keys=True)
        logger.info(f"Results saved to: {output_file}")
        
    except Exception as e:
        logger.error(f"Error saving results to JSON: {e}", exc_info=True)
        raise



def extract_trajectory_snapshots(trajectory_file: str, topology_file: str, 
                                output_dir: Path, n_snapshots: int = 100, 
                                start_fraction: float = 0.5, prefix: str = "snapshot") -> bool:
    """
    Extract evenly-spaced snapshots from trajectory.
    
    Parameters
    ----------
    trajectory_file : str
        Path to trajectory DCD file
    topology_file : str
        Path to topology PDB file
    output_dir : Path
        Directory to save snapshots
    n_snapshots : int
        Number of snapshots to extract (default: 100)
    start_fraction : float
        Fraction of trajectory to start from (default: 0.5 for second half)
    prefix : str
        Prefix for snapshot filenames
        
    Returns
    -------
    success : bool
        True if successful, False otherwise
    """
    try:
        import mdtraj
        
        logger.info(f"Extracting {n_snapshots} snapshots from trajectory...")
        logger.info(f"  Loading: {trajectory_file}")
        
        # Load trajectory
        traj = mdtraj.load(trajectory_file, top=topology_file)
        total_frames = len(traj)
        
        # Calculate start frame
        start_frame = int(total_frames * start_fraction)
        end_frame = total_frames
        n_frames_to_sample = end_frame - start_frame
        
        logger.info(f"  Total frames: {total_frames}")
        logger.info(f"  Extracting from frames {start_frame} to {end_frame} (second half)")
        
        # Ensure we don't request more snapshots than available
        actual_snapshots = min(n_snapshots, n_frames_to_sample)
        if actual_snapshots < n_snapshots:
            logger.warning(f"  Only {n_frames_to_sample} frames available, extracting {actual_snapshots} snapshots")
        
        # Calculate frame indices to extract (evenly spaced)
        frame_indices = np.linspace(start_frame, end_frame - 1, actual_snapshots, dtype=int)
        
        # Create output directory
        snapshot_dir = output_dir / "snapshots"
        snapshot_dir.mkdir(parents=True, exist_ok=True)
        
        # Extract and save snapshots
        logger.info(f"  Saving snapshots to: {snapshot_dir}")
        for i, frame_idx in enumerate(frame_indices, start=1):
            snapshot_file = snapshot_dir / f"{prefix}_{i:04d}.pdb"
            frame = traj[frame_idx]
            frame.save_pdb(str(snapshot_file))
            
            if i % 20 == 0:
                logger.info(f"    Saved {i}/{actual_snapshots} snapshots...")
        
        logger.info(f"  Successfully saved {actual_snapshots} snapshots")
        return True
        
    except ImportError:
        logger.warning("MDTraj not available, skipping snapshot extraction")
        logger.warning("Install with: conda install -c conda-forge mdtraj")
        return False
    except Exception as e:
        logger.error(f"Error extracting snapshots: {e}")
        return False
def run_gcncmc_simulation(protein_pdb: str, fragment_pdb: str, fragment_xml: str,
                          params: Dict[str, Any], output_dir: Path) -> Dict[str, Any]:
    """Main function to run GCNCMC simulation."""
    
    results = {
        "success": False,
        "error": None,
        "n_moves": 0,
        "n_accepted": 0,
        "acceptance_rate": 0.0,
        "final_N": 0,
    }
    
    try:
        # Validate inputs
        if not validate_inputs(protein_pdb, fragment_pdb, fragment_xml):
            raise ValueError("Input validation failed")
        
        # Load protein PDB
        logger.info(f"Loading protein PDB: {protein_pdb}")
        pdb = PDBFile(protein_pdb)
        
        # Add ghost molecules
        n_ghosts = params['n_ghosts']
        logger.info(f"Adding {n_ghosts} ghost molecules from {fragment_pdb}")
        ghost_pdb_path = output_dir / "system_with_ghosts.pdb"
        pdb.topology, pdb.positions, ghosts = grand.utils.add_ghosts(
            pdb.topology, pdb.positions, molfile=fragment_pdb, n=n_ghosts,
            pdb=str(ghost_pdb_path)
        )
        logger.info(f"Ghost molecule residue IDs: {ghosts[:min(5, len(ghosts))]}...")
        
        # Get fragment resname
        resname = None
        for residue in pdb.topology.residues():
            if residue.index == ghosts[0]:
                resname = residue.name
                logger.info(f"Fragment resname: {resname}")
                break
        
        # Create system with force field
        logger.info("Creating system with force field...")
        ff = ForceField("amber14-all.xml", "amber14/tip3p.xml", fragment_xml)
        
        # Determine hydrogen mass
        hydrogen_mass = 2.0 if params.get('hmr', False) else 1.0
        
        system = ff.createSystem(
            pdb.topology,
            nonbondedMethod=app.PME,
            nonbondedCutoff=1.2 * nanometers,
            switchDistance=10.0 * angstroms,
            constraints=None,
            rigidWater=False,
            hydrogenMass=hydrogen_mass * amu
        )
        
        # Apply protein constraints if requested
        protein_constraint = params.get('protein_constraint')
        if protein_constraint == 'zero_mass':
            system, _ = apply_zero_mass_constraint(
                system, pdb.topology, params.get('protein_resnames')
            )
        elif protein_constraint == 'flat_bottom':
            system, _, _ = apply_flat_bottom_restraints(
                system, pdb.topology, pdb.positions,
                force_constant=params.get('fb_force_constant', DEFAULT_FB_FORCE_CONSTANT),
                radius=params.get('fb_radius', DEFAULT_FB_RADIUS),
                protein_resnames=params.get('protein_resnames')
            )
        else:
            logger.info("No protein constraints applied")
        
        # Setup simulation parameters
        temperature = params['target_temp'] * kelvin
        timestep = params['timestep'] * femtoseconds
        friction = params['friction_coeff'] / picoseconds
        
        # Calculate GCNCMC parameters
        switching_time = params['switching_time'] * picoseconds
        n_prop = params['n_prop']
        n_pert = int((switching_time / (n_prop * timestep)) - 1)
        
        logger.info(f"GCNCMC parameters:")
        logger.info(f"  Switching time: {switching_time}")
        logger.info(f"  n_pert: {n_pert}, n_prop: {n_prop}")
        logger.info(f"  Adams B: {params['adams_b']}")
        
        # Create BAOAB integrator
        logger.info(f"Creating BAOAB integrator (T={temperature}, dt={timestep}, friction={friction})")
        integrator = BAOABIntegrator(temperature, friction, timestep)
        
        # Create output stem
        output_stem = output_dir.name
        
        # Parse sphere parameters
        sphere_radius = params.get('sphere_radius', DEFAULT_SPHERE_RADIUS) * angstroms
        sphere_centre = params.get('sphere_centre', None)
        reference_atoms = params.get('reference_atoms', None)

        # Validate sphere parameters
        if sphere_centre is None and reference_atoms is None:
            raise ValueError("Must specify either --sphere-centre or --reference-atoms for sphere sampler")

        if sphere_centre is not None:
            # Convert from list to Quantity
            sphere_centre = Quantity(np.array(sphere_centre), angstroms)
            logger.info(f"Using sphere center: {sphere_centre}")

        if reference_atoms is not None:
            logger.info(f"Using reference atoms to define sphere center: {reference_atoms}")

        # Create GCNCMC sphere sampler
        logger.info(f"Creating NonequilibriumGCMCSphereSampler...")
        logger.info(f"  Sphere radius: {sphere_radius}")
        ncmc_mover = grand.samplers.NonequilibriumGCMCSphereSampler(
            system=system,
            topology=pdb.topology,
            temperature=temperature,
            integrator=integrator,
            excessChemicalPotential=None,
            adams=params['adams_b'],
            standardVolume=None,
            nPertSteps=n_pert,
            nPropStepsPerPert=n_prop,
            timeStep=timestep,
            boxVectors=pdb.topology.getPeriodicBoxVectors(),
            resname=resname,
            sphereRadius=sphere_radius,
            sphereCentre=sphere_centre,
            referenceAtoms=reference_atoms,
            ghostFile=str(output_dir / f"{output_stem}_ghost_fragments.txt"),
            log=str(output_dir / f"{output_stem}_gcncmc.log"),
            rst=str(output_dir / f"{output_stem}_checkpoint.rst7"),
            dcd=str(output_dir / f"{output_stem}_production_raw.dcd"),
            overwrite=True,
            recordTraj=True,
        )
        
        # Create simulation object
        logger.info("Creating simulation object...")
        simulation = Simulation(pdb.topology, system, ncmc_mover.integrator)
        simulation.context.setPositions(pdb.positions)
        simulation.context.setVelocitiesToTemperature(temperature)
        simulation.context.setPeriodicBoxVectors(*pdb.topology.getPeriodicBoxVectors())

        # Zero out velocities for zero-mass atoms to prevent NaN coordinates
        if params.get('protein_constraint') == 'zero_mass':
            velocities = simulation.context.getState(getVelocities=True).getVelocities()
            protein_heavy_atoms = get_protein_heavy_atoms(pdb.topology, params.get('protein_resnames'))
            for atom_idx in protein_heavy_atoms:
                velocities[atom_idx] = openmm.Vec3(0, 0, 0) * nanometers/picoseconds
            simulation.context.setVelocities(velocities)

        # Add state data reporter
        state_log_file = output_dir / f"{output_stem}_state.log"
        state_reporter = StateDataReporter(
            str(state_log_file),
            reportInterval=DEFAULT_STATE_LOG_FREQUENCY,
            step=True,
            time=True,
            potentialEnergy=True,
            temperature=True,
            volume=True,
            density=True,
            separator='\t'
        )
        simulation.reporters.append(state_reporter)
        
        # Initialize GCNCMC sampler
        logger.info("Initializing GCNCMC sampler (switching off ghosts)...")
        ncmc_mover.initialise(simulation.context, simulation, ghosts)
        
        # Clear any existing fragments
        logger.info("Clearing any existing fragments from the system...")
        ncmc_mover.deleteAllMolecules()
        
        # Setup checkpoint system
        checkpoint_info = setup_checkpoint_system(
            output_dir, output_stem, params['checkpoint_interval'], params
        )
        
        # Energy minimization
        logger.info("Minimizing energy...")
        simulation.minimizeEnergy(
            tolerance=0.0001 * kilojoules / mole / nanometer,
            maxIterations=10000
        )
        logger.info("Minimization complete")
        
        # Save initial checkpoint
        save_checkpoint(simulation, ncmc_mover, 0, checkpoint_info)
        
        # Equilibration - MD
        logger.info("="*80)
        logger.info("EQUILIBRATION PHASE - MD")
        logger.info("="*80)
        equil_time = params['equil_time_ns'] * nanoseconds
        equil_md_steps = math.ceil(equil_time / timestep)
        logger.info(f"Running {equil_md_steps} MD equilibration steps ({equil_time})...")
        simulation.step(equil_md_steps)
        
        # Equilibration - GCNCMC
        logger.info("="*80)
        logger.info("EQUILIBRATION PHASE - GCNCMC")
        logger.info("="*80)
        equil_moves = params['equil_moves']
        logger.info(f"Running {equil_moves} GCNCMC equilibration moves...")
        for i in range(equil_moves):
            if (i + 1) % 50 == 0:
                logger.info(f"  Equilibration move {i + 1}/{equil_moves} (N={ncmc_mover.N})")
            simulation.step(1000)
            ncmc_mover.move(simulation.context, 1)
        
        n_accepted = ncmc_mover.tracked_variables.get('n_accepted', 0)
        n_moves = ncmc_mover.tracked_variables.get('n_moves', 1)
        equil_acceptance = n_accepted / max(1, n_moves)
        logger.info(f"Equilibration complete: {n_accepted}/{n_moves} moves accepted ({equil_acceptance:.2%})")
        logger.info(f"Current N = {ncmc_mover.N}")
        
        # Additional MD equilibration
        logger.info(f"Running {equil_md_steps // 2} additional MD equilibration steps...")
        simulation.step(int(equil_md_steps // 2))
        
        # Reset statistics before production
        ncmc_mover.reset()
        logger.info("Statistics reset for production run")
        
        # Production
        logger.info("="*80)
        logger.info("PRODUCTION PHASE")
        logger.info("="*80)
        n_moves_total = params['n_moves']
        md_per_move = params['md_per_move']
        checkpoint_interval = params['checkpoint_interval']
        
        logger.info(f"Running {n_moves_total} GCNCMC moves with {md_per_move} MD steps between")
        logger.info(f"Checkpointing every {checkpoint_interval} moves")
        
        for move in range(1, n_moves_total + 1):
            # Run MD steps
            simulation.step(md_per_move)
            
            # Perform GCNCMC move
            ncmc_mover.move(simulation.context, 1)
            ncmc_mover.report(simulation, data=True)
            
            # Periodic logging
            if move % 100 == 0:
                n_accepted = ncmc_mover.tracked_variables.get('n_accepted', 0)
                n_moves_done = ncmc_mover.tracked_variables.get('n_moves', 1)
                acceptance = n_accepted / max(1, n_moves_done)
                logger.info(f"Move {move}/{n_moves_total} | N={ncmc_mover.N} | "
                          f"Accepted: {n_accepted}/{n_moves_done} ({acceptance:.2%})")
            
            # Save checkpoint
            if move % checkpoint_interval == 0 or move == n_moves_total:
                save_checkpoint(simulation, ncmc_mover, move, checkpoint_info)
        
        # Save final structure
        logger.info("Saving final structure...")
        final_pdb = output_dir / f"{output_stem}_final.pdb"
        state = simulation.context.getState(getPositions=True)
        with open(final_pdb, 'w') as f:
            PDBFile.writeFile(simulation.topology, state.getPositions(), f, keepIds=True)
        
        # Post-processing trajectories
        logger.info("="*80)
        logger.info("POST-PROCESSING")
        logger.info("="*80)
        
        logger.info("Shifting ghost molecules out of simulation cell...")
        trj = grand.utils.shift_ghost_molecules(
            ghost_file=str(output_dir / f"{output_stem}_ghost_fragments.txt"),
            topology=str(ghost_pdb_path),
            trajectory=str(output_dir / f"{output_stem}_production_raw.dcd"),
        )
        
        logger.info("Aligning trajectory to protein...")
        aligned_traj = output_dir / f"{output_stem}_production.dcd"
        grand.utils.align_traj(
            t=trj,
            output=str(aligned_traj),
            reference=str(ghost_pdb_path)
        )

        # Extract snapshots from second half of trajectory
        if params.get('extract_snapshots', True):
            logger.info(f"Extracting {params.get('n_snapshots', 100)} snapshots from trajectory...")
            try:
                extract_trajectory_snapshots(
                    trajectory_file=str(aligned_traj),
                    topology_file=str(ghost_pdb_path),
                    output_dir=output_dir,
                    n_snapshots=params.get('n_snapshots', 100),
                    start_fraction=params.get('snapshot_start_fraction', 0.5),
                    prefix="snapshot"
                )
                logger.info("Snapshot extraction completed successfully")
            except Exception as e:
                logger.warning(f"Failed to extract snapshots: {e}")

        # Create restart script
        restart_info_file = checkpoint_info['checkpoint_dir'] / f"{output_stem}_restart_info.json"
        create_restart_script(restart_info_file, output_dir, "openmm_gcncmc_production.py")
        
        # Collect final results
        final_n_accepted = ncmc_mover.tracked_variables.get('n_accepted', 0)
        final_n_moves = ncmc_mover.tracked_variables.get('n_moves', 1)
        final_acceptance = final_n_accepted / max(1, final_n_moves)
        
        results.update({
            "success": True,
            "n_moves": final_n_moves,
            "n_accepted": final_n_accepted,
            "acceptance_rate": final_acceptance,
            "final_N": ncmc_mover.N,
            "final_pdb": str(final_pdb),
            "trajectory_file": str(aligned_traj),
            "checkpoint_dir": str(checkpoint_info['checkpoint_dir']),
            "ghost_pdb": str(ghost_pdb_path),
        })
        
        logger.info("GCNCMC simulation completed successfully")
        
    except Exception as e:
        logger.error(f"GCNCMC simulation failed: {e}", exc_info=True)
        results["error"] = str(e)
    
    return results


def handle_restart_mode(args):
    """Handle simulation restart from checkpoint."""
    print(f"Restart mode: Loading from {args.restart}")
    
    # Load restart information
    restart_info = load_restart_state(args.restart)
    if not restart_info:
        print("Failed to load restart information!")
        sys.exit(1)
    
    print(f"Continuing from move {restart_info['move']}")
    print(f"Previous N: {restart_info.get('current_N', 'unknown')}")
    print(f"Previous acceptance rate: {restart_info.get('acceptance_rate', 0):.2%}")
    
    # Get parameters from restart info
    saved_params = restart_info.get('params', {})
    
    # TODO: Implement restart logic
    # This would involve:
    # 1. Loading the saved state XML
    # 2. Reconstructing the system
    # 3. Continuing the simulation
    
    logger.error("Restart functionality not yet fully implemented")
    logger.info("Please manually continue from the saved state files:")
    logger.info(f"  State XML: {restart_info.get('latest_state_xml')}")
    logger.info(f"  Structure PDB: {restart_info.get('latest_structure_pdb')}")
    sys.exit(1)


def main():
    """Main function to parse arguments and run GCNCMC simulation."""
    parser = argparse.ArgumentParser(
        description=f"OpenMM GCNCMC Fragment Insertion (v{SCRIPT_VERSION})",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Examples:
  # Regular run
  python %(prog)s protein.pdb fragment.pdb fragment.xml --B 0.5

  # With protein constraints
  python %(prog)s protein.pdb fragment.pdb fragment.xml --B 0.5 --protein-constraint zero_mass

  # With flat-bottom restraints
  python %(prog)s protein.pdb fragment.pdb fragment.xml --B 0.5 \
      --protein-constraint flat_bottom --fb-force-constant 10.0 --fb-radius 1.5

  # Restart from checkpoint
  python %(prog)s --restart output/protein_fragment_B0p5_20250930_143052/checkpoints/restart_info.json

  # With JSON config
  python %(prog)s --json-config config.json

Output directory format: protein_fragment_B{value}_{date}_{time}
Example: lysozyme_benzene_B0p50_20250930_143052/
"""
    )

    # Positional arguments (optional when using --restart or --json-config)
    parser.add_argument("protein_pdb", nargs="?", help="Input protein PDB file")
    parser.add_argument("fragment_pdb", nargs="?", help="Fragment PDB file")
    parser.add_argument("fragment_xml", nargs="?", help="Fragment force field XML file")

    # Restart functionality
    parser.add_argument("--restart", type=str, help="Restart from checkpoint JSON file")
    parser.add_argument("--continue-moves", type=int, help="Additional moves to run when restarting")

    # Configuration
    parser.add_argument("--json-config", type=str, help="JSON configuration file path")
    parser.add_argument("--log-level", default="INFO", choices=["DEBUG", "INFO", "WARNING", "ERROR"])

    # GCNCMC parameters
    parser.add_argument("--B", "--adams-b", dest="adams_b", type=float, default=DEFAULT_ADAMS_B,
                       help=f"Adams B value (default: {DEFAULT_ADAMS_B})")
    parser.add_argument("--n-ghosts", type=int, default=DEFAULT_N_GHOSTS,
                       help=f"Number of ghost molecules (default: {DEFAULT_N_GHOSTS})")
    parser.add_argument("--switching-time", type=float, default=DEFAULT_SWITCHING_TIME,
                       help=f"GCNCMC switching time in ps (default: {DEFAULT_SWITCHING_TIME})")
    parser.add_argument("--n-prop", type=int, default=DEFAULT_N_PROP,
                       help=f"Number of propagation steps per perturbation (default: {DEFAULT_N_PROP})")
    parser.add_argument("--nmoves", type=int, default=DEFAULT_N_MOVES,
                       help=f"Number of production GCNCMC moves (default: {DEFAULT_N_MOVES})")
    parser.add_argument("--mdpermove", type=int, default=DEFAULT_MD_STEPS_PER_MOVE,
                       help=f"MD steps between GCNCMC moves (default: {DEFAULT_MD_STEPS_PER_MOVE})")

    # Sphere sampler parameters
    parser.add_argument("--sphere-radius", type=float, default=DEFAULT_SPHERE_RADIUS,
                       help=f"Radius of GCMC sphere in Angstroms (default: {DEFAULT_SPHERE_RADIUS})")
    parser.add_argument("--sphere-centre", type=float, nargs=3, metavar=('X', 'Y', 'Z'),
                       help="Sphere center coordinates in Angstroms (e.g., --sphere-centre 10.0 15.0 20.0)")
    parser.add_argument("--reference-atoms", type=str,
                       help='Reference atoms for sphere center as JSON list of dicts (e.g., \'[{"name": "CA", "resname": "LIG", "resid": "123"}]\')')

    # Equilibration
    parser.add_argument("--equil-time", type=float, default=DEFAULT_EQUIL_TIME_NS,
                       help=f"MD equilibration time in ns (default: {DEFAULT_EQUIL_TIME_NS})")
    parser.add_argument("--equil-moves", type=int, default=DEFAULT_EQUIL_MOVES,
                       help=f"Number of GCNCMC equilibration moves (default: {DEFAULT_EQUIL_MOVES})")

    # MD parameters
    parser.add_argument("--target-temp", type=float, default=DEFAULT_TARGET_TEMP,
                       help=f"Target temperature in Kelvin (default: {DEFAULT_TARGET_TEMP})")
    parser.add_argument("--timestep", type=float, default=DEFAULT_TIMESTEP,
                       help=f"Integration timestep in femtoseconds (default: {DEFAULT_TIMESTEP})")
    parser.add_argument("--friction-coeff", type=float, default=DEFAULT_FRICTION_COEFF,
                       help=f"Langevin friction coefficient in ps^-1 (default: {DEFAULT_FRICTION_COEFF})")
    parser.add_argument("--hmr", action="store_true", help="Use hydrogen mass repartitioning (4fs timestep)")

    # Protein constraints
    parser.add_argument("--protein-constraint", choices=["zero_mass", "flat_bottom"],
                       default="zero_mass",
                       help="Protein heavy atom constraint method (default: zero_mass)")
    parser.add_argument("--fb-force-constant", type=float, default=DEFAULT_FB_FORCE_CONSTANT,
                       help=f"Flat-bottom force constant in kcal/mol/A^2 (default: {DEFAULT_FB_FORCE_CONSTANT})")
    parser.add_argument("--fb-radius", type=float, default=DEFAULT_FB_RADIUS,
                       help=f"Flat-bottom radius in Angstroms (default: {DEFAULT_FB_RADIUS})")
    parser.add_argument("--protein-resnames", type=str, nargs="+",
                       help="Custom protein residue names to constrain")

    # Output control
    parser.add_argument("--checkpoint-interval", type=int, default=DEFAULT_CHECKPOINT_INTERVAL,
                       help=f"Save checkpoint every N moves (default: {DEFAULT_CHECKPOINT_INTERVAL})")
    parser.add_argument("--output-dir", type=str, default=DEFAULT_OUTPUT_DIR,
                       help=f"Base output directory (default: {DEFAULT_OUTPUT_DIR})")
    parser.add_argument("--no-run-directory", action="store_true",
                       help="Don't create timestamped run directory")
    parser.add_argument("--output-json", type=str, help="Custom name for results JSON file")

    # Snapshot extraction arguments
    parser.add_argument("--extract-snapshots", action="store_true", default=True,
                       help="Extract snapshots from second half of trajectory (default: True)")
    parser.add_argument("--no-snapshots", dest="extract_snapshots", action="store_false",
                       help="Skip snapshot extraction")
    parser.add_argument("--n-snapshots", type=int, default=100,
                       help="Number of snapshots to extract (default: 100)")
    parser.add_argument("--snapshot-start-fraction", type=float, default=0.5,
                       help="Fraction of trajectory to start extracting from (default: 0.5 for second half)")

    # Version
    parser.add_argument("--version", action="version", version=f"%(prog)s v{SCRIPT_VERSION}")

    args = parser.parse_args()

    # Check library availability
    if not all([OPENMM_AVAILABLE, OPENMMTOOLS_AVAILABLE, GRANDLIG_AVAILABLE, NUMPY_AVAILABLE]):
        print("\nERROR: Required libraries are not available!")
        print("Please install missing libraries and activate the grandlig conda environment:")
        print("  conda activate grandlig")
        sys.exit(1)

    # Handle restart mode
    if args.restart:
        return handle_restart_mode(args)

    # Load JSON config if provided
    config = {}
    if args.json_config:
        with open(args.json_config, 'r') as f:
            config = json.load(f)

    # CLI arguments override JSON config
    cli_args = {k: v for k, v in vars(args).items() if v is not None}
    config.update(cli_args)

    # Validate required arguments
    protein_pdb = config.get("protein_pdb")
    fragment_pdb = config.get("fragment_pdb")
    fragment_xml = config.get("fragment_xml")

    if not all([protein_pdb, fragment_pdb, fragment_xml]):
        parser.error("protein_pdb, fragment_pdb, and fragment_xml must be provided via command line or JSON config.")

    # Extract names for directory creation
    protein_name = Path(protein_pdb).stem
    fragment_name = Path(fragment_pdb).stem
    adams_b = config.get('adams_b', DEFAULT_ADAMS_B)

    # Create run directory with format: protein_fragment_B{value}_{date}_{time}
    run_dir = create_run_directory(
        protein_name, fragment_name, adams_b,
        config.get('output_dir', DEFAULT_OUTPUT_DIR),
        config.get('no_run_directory', False)
    )

    # Setup logging
    main_log_file = run_dir / "main.log"
    setup_logging(config.get('log_level', 'INFO'), str(main_log_file))

    logger.info(f"OpenMM GCNCMC Sphere Sampler v{SCRIPT_VERSION}")
    logger.info(f"Run directory: {run_dir}")

    # Adjust timestep if HMR is enabled
    if config.get('hmr', False):
        config['timestep'] = 4.0
        logger.info("HMR enabled: timestep set to 4.0 fs")

    # Parse reference_atoms if provided as JSON string
    reference_atoms = config.get('reference_atoms')
    if reference_atoms and isinstance(reference_atoms, str):
        try:
            reference_atoms = json.loads(reference_atoms)
        except json.JSONDecodeError as e:
            logger.error(f"Failed to parse --reference-atoms JSON: {e}")
            sys.exit(1)

    # Prepare parameters
    params = {
        'adams_b': config.get('adams_b', DEFAULT_ADAMS_B),
        'n_ghosts': config.get('n_ghosts', DEFAULT_N_GHOSTS),
        'switching_time': config.get('switching_time', DEFAULT_SWITCHING_TIME),
        'n_prop': config.get('n_prop', DEFAULT_N_PROP),
        'n_moves': config.get('nmoves', DEFAULT_N_MOVES),
        'md_per_move': config.get('mdpermove', DEFAULT_MD_STEPS_PER_MOVE),
        'equil_time_ns': config.get('equil_time', DEFAULT_EQUIL_TIME_NS),
        'equil_moves': config.get('equil_moves', DEFAULT_EQUIL_MOVES),
        'target_temp': config.get('target_temp', DEFAULT_TARGET_TEMP),
        'timestep': config.get('timestep', DEFAULT_TIMESTEP),
        'friction_coeff': config.get('friction_coeff', DEFAULT_FRICTION_COEFF),
        'hmr': config.get('hmr', False),
        'protein_constraint': config.get('protein_constraint'),
        'fb_force_constant': config.get('fb_force_constant', DEFAULT_FB_FORCE_CONSTANT),
        'fb_radius': config.get('fb_radius', DEFAULT_FB_RADIUS),
        'protein_resnames': config.get('protein_resnames'),
        'checkpoint_interval': config.get('checkpoint_interval', DEFAULT_CHECKPOINT_INTERVAL),
        'sphere_radius': config.get('sphere_radius', DEFAULT_SPHERE_RADIUS),
        'sphere_centre': config.get('sphere_centre'),
        'reference_atoms': reference_atoms,
        'extract_snapshots': config.get('extract_snapshots', True),
        'n_snapshots': config.get('n_snapshots', 100),
        'snapshot_start_fraction': config.get('snapshot_start_fraction', 0.5),
    }

    try:
        # Run the GCNCMC simulation
        results = run_gcncmc_simulation(protein_pdb, fragment_pdb, fragment_xml, params, run_dir)

        # Save results to JSON
        json_output_name = config.get('output_json', 'results.json')
        json_output_path = run_dir / json_output_name
        save_results_to_json(results, str(json_output_path), run_options=params)

        # Print summary
        print("\n" + "="*80)
        print("GCNCMC SPHERE SAMPLER SIMULATION SUMMARY")
        print("="*80)

        if results['success']:
            print(f"Success: GCNCMC simulation completed")
            print(f"Total moves: {results['n_moves']}")
            print(f"Accepted: {results['n_accepted']}")
            print(f"Acceptance rate: {results['acceptance_rate']:.2%}")
            print(f"Final N: {results['final_N']}")

            print("\n--- Output Files ---")
            print(f"   Run Directory: {run_dir}")
            print(f"   Final PDB: {results['final_pdb']}")
            print(f"   Trajectory (DCD): {results['trajectory_file']}")
            print(f"   Checkpoint Directory: {results['checkpoint_dir']}")
            print(f"   Results JSON: {json_output_path}")

            print("\n--- Log Files ---")
            print(f"   Main Log: {main_log_file}")
            print(f"   GCNCMC Log: {run_dir}/{run_dir.name}_gcncmc.log")
            print(f"   State Log: {run_dir}/{run_dir.name}_state.log")

            print("\n--- Restart Information ---")
            restart_info_file = Path(results['checkpoint_dir']) / f"{run_dir.name}_restart_info.json"
            print(f"   Restart info: {restart_info_file}")
            print(f"   To continue simulation:")
            print(f"   python {sys.argv[0]} --restart {restart_info_file}")

        else:
            print(f"Failure: {results.get('error', 'Unknown error')}")

        print("="*80)

        if not results['success']:
            sys.exit(1)

    except Exception as e:
        logger.error(f"Script execution failed: {e}", exc_info=True)
        sys.exit(1)


if __name__ == "__main__":
    main()
