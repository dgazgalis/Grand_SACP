# GCNCMC Fragment Insertion Project

This project contains GCNCMC (Grand Canonical Nonequilibrium Candidate Monte Carlo) fragment insertion simulations using OpenMM and grandlig.

## Directory Structure

```
project/
├── docs/                          # Documentation
│   ├── QUICK_START.txt           # Quick reference for system sampler
│   ├── SPHERE_SAMPLER_QUICK_START.txt  # Quick reference for sphere sampler
│   ├── GCNCMC_USER_GUIDE.md      # Comprehensive user guide
│   ├── SYSTEM_VS_SPHERE_SAMPLER.md    # Comparison of both samplers
│   ├── IMPLEMENTATION_SUMMARY.md # Implementation details
│   ├── example_config.json       # Example config for system sampler
│   ├── example_sphere_config.json     # Example config for sphere sampler (fixed center)
│   └── example_sphere_config_refatoms.json  # Example config (dynamic center)
├── scripts/                       # Simulation scripts
│   ├── openmm_gcncmc_production.py    # System-wide sampler
│   ├── openmm_gcncmc_sphere.py        # Sphere sampler
│   ├── extract_snapshots.py           # Snapshot extraction
│   └── README.md                      # Script documentation
├── protein/                       # Protein PDB files
├── fragments/                     # Fragment PDB files
└── templates/                     # Fragment force field XML files
```

## Available Scripts

All scripts are located in `scripts/`:

- **`parameterize_ligand.py`** - Generate force fields from SDF/MOL files
- **`openmm_gcncmc_production.py`** - System-wide fragment sampling
- **`openmm_gcncmc_sphere.py`** - Sphere-constrained fragment sampling
- **`extract_snapshots.py`** - Extract snapshots from trajectories

See `scripts/README.md` for detailed usage.

## Quick Start

### 1. Prepare Input Files

**Option A: If you already have force fields**
```bash
# Protein structure (must be pre-solvated with water box)
cp your_protein_solvated.pdb project/protein/

# Fragment molecules
cp benzene.pdb project/fragments/

# Fragment force fields
cp benzene.xml project/templates/
```

**Option B: Generate force fields from SDF (recommended)**
```bash
cd project/scripts

# Parameterize fragment from SDF file
./parameterize_ligand.py benzene.sdf --resname BNZ --net-charge 0 -fd

# Move outputs to project directories
mv benzene.pdb ../fragments/
mv benzene.xml ../templates/

# Still need protein
cp your_protein.pdb ../protein/
```

### 2. Run System Sampler (Discovery)

Explore fragment binding across entire protein:

```bash
./scripts/openmm_gcncmc_production.py \
    protein/protein_solvated.pdb \
    fragments/benzene.pdb \
    templates/benzene.xml \
    --B 0.5 \
    --nmoves 2000 \
    --hmr \
    --protein-constraint flat_bottom
```

### 3. Run Sphere Sampler (Characterization)

Focus on specific binding site:

```bash
./scripts/openmm_gcncmc_sphere.py \
    protein/protein_solvated.pdb \
    fragments/benzene.pdb \
    templates/benzene.xml \
    --B 0.5 \
    --sphere-centre 15.0 20.0 25.0 \
    --sphere-radius 10.0 \
    --nmoves 2000 \
    --hmr \
    --protein-constraint flat_bottom
```

### 4. Or Use JSON Config

```bash
# Copy and edit example config
cp docs/example_config.json my_simulation.json

# Run with config
./scripts/openmm_gcncmc_production.py --json-config my_simulation.json
```

## Output

Results are saved in timestamped directories:
```
protein_fragment_B0p50_20250930_143052/
├── checkpoints/           # Simulation checkpoints
├── snapshots/            # 100 trajectory snapshots
├── *_production.dcd      # Aligned trajectory
├── *_final.pdb           # Final structure
├── *_gcncmc.log         # GCNCMC statistics
├── main.log             # Main simulation log
└── results.json         # Results summary
```

## Documentation

- **Detailed guide**: See `docs/GCNCMC_USER_GUIDE.md`
- **Sphere sampler**: See `docs/SPHERE_SAMPLER_QUICK_START.txt`
- **Comparison**: See `docs/SYSTEM_VS_SPHERE_SAMPLER.md`

## Requirements

```bash
conda activate grandlig
```

Required packages:
- OpenMM
- openmmtools
- grandlig
- MDTraj
- NumPy

## Which Sampler Should I Use?

**System Sampler** (`openmm_gcncmc_production.py`):
- ✓ Discovering binding sites
- ✓ Initial screening
- ✓ Multiple site exploration
- ✓ No prior knowledge needed

**Sphere Sampler** (`openmm_gcncmc_sphere.py`):
- ✓ Known binding site
- ✓ Detailed characterization
- ✓ Focused sampling
- ✓ Better statistics for specific region

See `docs/SYSTEM_VS_SPHERE_SAMPLER.md` for detailed comparison.

## Support

For issues or questions, consult the documentation in `docs/` or visit:
https://grandlig.readthedocs.io/
