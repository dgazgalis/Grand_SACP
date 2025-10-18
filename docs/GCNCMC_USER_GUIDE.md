# OpenMM GCNCMC Production Script - User Guide

Version 1.0.0

## Overview

This script performs grand canonical Monte Carlo (GCMC) and nonequilibrium candidate Monte Carlo (GCNCMC) simulations using OpenMM and grandlig to randomly insert and delete fragment molecules at a custom Adams B value.

## Key Features

✓ **Automatic directory naming**: `protein_fragment_B{value}_{date}_{time}`
✓ **BAOAB integrator** for efficient dynamics
✓ **GCNCMC system sampler** for enhanced acceptance
✓ **Protein constraints** (zero mass or flat-bottom restraints)
✓ **Comprehensive checkpoint system** with JSON restart info
✓ **JSON configuration support**
✓ **Detailed logging** and results tracking

## Directory Naming Convention

Output directories are automatically named using the format:

```
{protein_stem}_{fragment_stem}_B{B_value}_{YYYYMMDD}_{HHMMSS}/
```

**Examples:**
- `lysozyme_benzene_B0p50_20250930_143052/`
- `braf_fragment1_B1p25_20251001_091530/`

The B value uses "p" instead of "." (B0.5 → B0p50)

## Quick Start

### Basic Usage

```bash
python openmm_gcncmc_production.py protein.pdb fragment.pdb fragment.xml --B 0.5
```

### With Protein Constraints

```bash
# Zero mass (frozen protein)
python openmm_gcncmc_production.py protein.pdb fragment.pdb fragment.xml \
    --B 0.5 --protein-constraint zero_mass

# Flat-bottom restraints (flexible protein)
python openmm_gcncmc_production.py protein.pdb fragment.pdb fragment.xml \
    --B 0.5 --protein-constraint flat_bottom \
    --fb-force-constant 10.0 --fb-radius 1.5
```

### With JSON Config

```bash
python openmm_gcncmc_production.py --json-config example_config.json
```

### Production Run Example

```bash
python openmm_gcncmc_production.py \
    lysozyme_solvated.pdb \
    benzene.pdb \
    benzene.xml \
    --B 0.5 \
    --nmoves 2000 \
    --mdpermove 5000 \
    --hmr \
    --protein-constraint flat_bottom \
    --fb-force-constant 10.0 \
    --fb-radius 1.5 \
    --checkpoint-interval 100 \
    --output-dir my_simulations
```

This creates: `my_simulations/lysozyme_benzene_B0p50_20250930_143052/`

## Command-Line Arguments

### Required (unless using --restart or --json-config)

```
positional arguments:
  protein_pdb          Input protein PDB file
  fragment_pdb         Fragment PDB file
  fragment_xml         Fragment force field XML file
```

### GCNCMC Parameters

```
--B, --adams-b FLOAT     Adams B value (default: 0.5)
--n-ghosts INT           Number of ghost molecules (default: 50)
--switching-time FLOAT   GCNCMC switching time in ps (default: 1.0)
--n-prop INT             Propagation steps per perturbation (default: 50)
--nmoves INT             Number of production GCNCMC moves (default: 1000)
--mdpermove INT          MD steps between GCNCMC moves (default: 5000)
```

### Equilibration

```
--equil-time FLOAT       MD equilibration time in ns (default: 2.0)
--equil-moves INT        Number of GCNCMC equilibration moves (default: 150)
```

### MD Parameters

```
--target-temp FLOAT      Target temperature in Kelvin (default: 298.0)
--timestep FLOAT         Integration timestep in femtoseconds (default: 2.0)
--friction-coeff FLOAT   Langevin friction coefficient in ps^-1 (default: 1.0)
--hmr                    Use hydrogen mass repartitioning (4fs timestep)
```

### Protein Constraints

```
--protein-constraint {zero_mass,flat_bottom}
                        Protein heavy atom constraint method
--fb-force-constant FLOAT
                        Flat-bottom force constant in kcal/mol/A^2 (default: 10.0)
--fb-radius FLOAT       Flat-bottom radius in Angstroms (default: 1.5)
--protein-resnames STR [STR ...]
                        Custom protein residue names to constrain
```

### Output Control

```
--checkpoint-interval INT
                        Save checkpoint every N moves (default: 100)
--output-dir STR        Base output directory (default: output)
--no-run-directory      Don't create timestamped run directory
--output-json STR       Custom name for results JSON file
```

### Other

```
--restart STR           Restart from checkpoint JSON file
--continue-moves INT    Additional moves to run when restarting
--json-config STR       JSON configuration file path
--log-level {DEBUG,INFO,WARNING,ERROR}
                        Logging level (default: INFO)
--version               Show version and exit
```

## Output Structure

After running, the output directory will contain:

```
lysozyme_benzene_B0p50_20250930_143052/
├── checkpoints/
│   ├── lysozyme_benzene_B0p50_20250930_143052_move_100_state.xml
│   ├── lysozyme_benzene_B0p50_20250930_143052_move_100_structure.pdb
│   ├── lysozyme_benzene_B0p50_20250930_143052_move_200_state.xml
│   ├── lysozyme_benzene_B0p50_20250930_143052_move_200_structure.pdb
│   ├── ...
│   ├── lysozyme_benzene_B0p50_20250930_143052_latest_state.xml
│   ├── lysozyme_benzene_B0p50_20250930_143052_latest_structure.pdb
│   └── lysozyme_benzene_B0p50_20250930_143052_restart_info.json
├── lysozyme_benzene_B0p50_20250930_143052_final.pdb
├── lysozyme_benzene_B0p50_20250930_143052_ghost_fragments.txt
├── lysozyme_benzene_B0p50_20250930_143052_gcncmc.log
├── lysozyme_benzene_B0p50_20250930_143052_state.log
├── lysozyme_benzene_B0p50_20250930_143052_checkpoint.rst7
├── lysozyme_benzene_B0p50_20250930_143052_production_raw.dcd
├── lysozyme_benzene_B0p50_20250930_143052_production.dcd
├── system_with_ghosts.pdb
├── main.log
├── results.json
└── restart_simulation.py
```

### Key Files

| File | Description |
|------|-------------|
| `checkpoints/` | Directory with periodic checkpoints |
| `*_restart_info.json` | Restart information (step, acceptance, etc.) |
| `*_latest_state.xml` | Latest simulation state for restart |
| `*_latest_structure.pdb` | Latest structure for restart |
| `*_final.pdb` | Final structure |
| `*_production.dcd` | Aligned trajectory (ghosts removed) |
| `*_gcncmc.log` | GCNCMC sampler log with statistics |
| `*_state.log` | Thermodynamic state data (energy, temp, etc.) |
| `main.log` | Main script log |
| `results.json` | JSON summary of results |
| `system_with_ghosts.pdb` | Topology including ghost molecules |

## JSON Configuration

Create a JSON file to specify all parameters:

```json
{
  "protein_pdb": "protein_solvated.pdb",
  "fragment_pdb": "benzene.pdb",
  "fragment_xml": "benzene.xml",
  "adams_b": 0.5,
  "n_ghosts": 50,
  "nmoves": 2000,
  "mdpermove": 5000,
  "protein_constraint": "flat_bottom",
  "fb_force_constant": 10.0,
  "fb_radius": 1.5,
  "hmr": true,
  "output_dir": "my_simulations"
}
```

Run with:
```bash
python openmm_gcncmc_production.py --json-config config.json
```

Command-line arguments override JSON config values.

## Checkpoint and Restart System

### Automatic Checkpointing

Checkpoints are saved automatically every N moves (default: 100):
- State XML file (positions, velocities, box vectors)
- Structure PDB file
- Restart info JSON (move number, acceptance rate, etc.)
- Latest files (symlinks to most recent checkpoint)

### Restart from Checkpoint

```bash
python openmm_gcncmc_production.py \
    --restart output/protein_fragment_B0p5_20250930_143052/checkpoints/restart_info.json
```

Or use the auto-generated restart script:
```bash
cd output/protein_fragment_B0p5_20250930_143052
python restart_simulation.py
```

**Note**: Full restart functionality is partially implemented. Currently shows restart info but requires manual continuation.

## Protein Constraint Methods

### Zero Mass

Sets protein heavy atom masses to zero, completely freezing them.

**Pros:**
- Simple and fast
- Protein completely rigid
- No thermal fluctuations

**Cons:**
- May be too restrictive
- No protein flexibility

**Usage:**
```bash
--protein-constraint zero_mass
```

### Flat-Bottom Restraints

Applies harmonic restraints beyond a threshold distance:
```
E = 0                if r < r₀
E = 0.5*k*(r-r₀)²   if r ≥ r₀
```

**Pros:**
- Allows natural thermal fluctuations
- Protein can adjust to fragment binding
- Tunable via k and r₀

**Cons:**
- Requires parameter selection
- Additional computational cost

**Usage:**
```bash
--protein-constraint flat_bottom \
--fb-force-constant 10.0 \
--fb-radius 1.5
```

**Parameter Guidelines:**
- **k = 5-10**: Weak restraint, more flexibility
- **k = 10-15**: Moderate restraint (recommended)
- **k = 15-20**: Strong restraint, more rigid
- **r₀ = 1.0**: Tight (typical thermal fluctuations)
- **r₀ = 1.5**: Moderate (recommended)
- **r₀ = 2.0**: Loose (larger movements allowed)

## Understanding the B Value

The Adams B parameter controls insertion/deletion equilibrium:

```
B = exp(β*μₑₓ) * V₀/V
```

where:
- β = 1/(kT)
- μₑₓ = excess chemical potential
- V₀ = standard volume per molecule
- V = system volume

**Effect:**
- **Higher B** → More insertions → Higher effective concentration
- **Lower B** → Fewer insertions → Lower effective concentration

**Typical ranges:**
- B = 0.1-0.5: Low occupancy
- B = 0.5-1.0: Moderate occupancy
- B = 1.0-2.0: High occupancy

## Monitoring Simulation Progress

### Real-time Monitoring

Watch the main log:
```bash
tail -f output/protein_fragment_B0p50_20250930_143052/main.log
```

Watch GCNCMC statistics:
```bash
tail -f output/protein_fragment_B0p50_20250930_143052/*_gcncmc.log
```

### Check Acceptance Rate

```bash
grep "acceptance" output/protein_fragment_B0p50_20250930_143052/*_gcncmc.log | tail -1
```

Aim for 20-40% acceptance rate.

### Check Current N

```bash
grep "N=" output/protein_fragment_B0p50_20250930_143052/main.log | tail -5
```

## Troubleshooting

### Low Acceptance Rate (<10%)

**Causes:**
- Switching time too short
- B value too high
- Poor initial equilibration

**Solutions:**
```bash
--switching-time 2.0          # Increase from 1.0
--B 0.3                        # Decrease from 0.5
--equil-time 5.0              # Increase from 2.0
--equil-moves 300             # Increase from 150
```

### System Explosion

**Symptoms:**
- "Particle coordinate is NaN"
- Energy spikes
- Simulation crashes

**Solutions:**
- Ensure protein constraints are applied
- Check force field parameters
- Verify input structures are reasonable
- Run longer minimization (edit script if needed)

### High Protein Drift

**Symptoms:**
- Protein moves significantly from starting position
- Large RMSD values

**Solutions:**
```bash
# Use tighter restraints
--fb-force-constant 15.0      # Increase from 10.0
--fb-radius 1.0               # Decrease from 1.5

# Or freeze protein
--protein-constraint zero_mass
```

### Out of Memory

**Causes:**
- Too many ghost molecules
- Long trajectories

**Solutions:**
```bash
--n-ghosts 30                 # Reduce from 50
# Or add to script: reduce trajectory save frequency
```

## Best Practices

1. **Start Small**: Test with 100-200 moves before production
2. **Monitor Acceptance**: Aim for 20-40%
3. **Equilibrate Properly**: 2-5 ns MD + 150-300 GCNCMC moves
4. **Checkpoint Frequently**: Every 50-100 moves
5. **Use HMR for Speed**: `--hmr` enables 4fs timestep
6. **Protein Constraints**: Start with flat-bottom, adjust as needed
7. **B Value Tuning**: Start at 0.5, adjust based on occupancy

## Example Workflows

### 1. Quick Test Run

```bash
python openmm_gcncmc_production.py \
    protein.pdb fragment.pdb fragment.xml \
    --B 0.5 \
    --nmoves 100 \
    --protein-constraint zero_mass
```

### 2. Production Run with Flexible Protein

```bash
python openmm_gcncmc_production.py \
    protein.pdb fragment.pdb fragment.xml \
    --B 0.5 \
    --nmoves 2000 \
    --mdpermove 5000 \
    --hmr \
    --protein-constraint flat_bottom \
    --fb-force-constant 10.0 \
    --fb-radius 1.5 \
    --checkpoint-interval 100 \
    --equil-time 5.0 \
    --equil-moves 300
```

### 3. High-Throughput with JSON Config

Create multiple config files:
- `config_B0.3.json`
- `config_B0.5.json`
- `config_B0.8.json`

Run in parallel:
```bash
python openmm_gcncmc_production.py --json-config config_B0.3.json &
python openmm_gcncmc_production.py --json-config config_B0.5.json &
python openmm_gcncmc_production.py --json-config config_B0.8.json &
```

## Version History

**v1.0.0** (2025-09-30)
- Initial release
- Automatic directory naming: protein_fragment_B{value}_{date}_{time}
- Comprehensive checkpoint system
- JSON configuration support
- Protein constraints (zero mass and flat-bottom)
- Following BRAF-MD script conventions

## Support

For issues or questions:
1. Check this guide and troubleshooting section
2. Review log files in output directory
3. Consult grandlig documentation: https://grandlig.readthedocs.io/
4. Contact: Check README.md for maintainer information