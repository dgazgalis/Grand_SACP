# GCNCMC Simulation Scripts

This directory contains the main simulation scripts for GCNCMC fragment insertion.

## Available Scripts

### 1. `parameterize_ligand.py` - Fragment Force Field Generator

Generates OpenMM XML force field files from SDF/MOL structures using AmberTools.

**Usage:**
```bash
./parameterize_ligand.py fragment.sdf --resname BNZ --net-charge 0
```

**What it does:**
- Uses Antechamber to generate AM1-BCC charges
- Creates GAFF parameters with parmchk2
- Converts to OpenMM XML format
- Generates both PDB and XML files ready for GCNCMC

**Output:**
- `fragment.pdb` - Fragment structure
- `fragment.xml` - OpenMM force field

**When to use:**
- Creating force fields for new fragments
- Before running GCNCMC simulations
- Parameterizing small molecules

**Example workflow:**
```bash
# 1. Parameterize fragment
./parameterize_ligand.py benzene.sdf --resname BNZ --net-charge 0

# 2. Move outputs to project directories
mv benzene.pdb ../fragments/
mv benzene.xml ../templates/

# 3. Run GCNCMC
./openmm_gcncmc_production.py \
    ../protein/protein.pdb \
    ../fragments/benzene.pdb \
    ../templates/benzene.xml \
    --B 0.5
```

---

### 2. `openmm_gcncmc_production.py` - System-Wide Sampler

Samples fragments throughout the entire simulation box.

**Usage:**
```bash
./openmm_gcncmc_production.py protein.pdb fragment.pdb fragment.xml --B 0.5
```

**When to use:**
- Discovery of binding sites
- Initial fragment screening
- Exploring multiple sites simultaneously
- No prior knowledge of binding location

**Documentation:** See `../docs/QUICK_START.txt`

---

### 3. `openmm_gcncmc_sphere.py` - Sphere Sampler

Samples fragments only within a defined spherical region.

**Usage (fixed center):**
```bash
./openmm_gcncmc_sphere.py protein.pdb fragment.pdb fragment.xml \
    --B 0.5 --sphere-centre 15.0 20.0 25.0 --sphere-radius 10.0
```

**Usage (dynamic center):**
```bash
./openmm_gcncmc_sphere.py protein.pdb fragment.pdb fragment.xml \
    --B 0.5 --reference-atoms '[{"name": "CA", "resname": "LIG", "resid": "123"}]' \
    --sphere-radius 10.0
```

**When to use:**
- Characterizing known binding sites
- Focused sampling on specific region
- Follow-up after system sampler discovery
- Better statistics for specific site

**Documentation:** See `../docs/SPHERE_SAMPLER_QUICK_START.txt`

---

### 4. `extract_snapshots.py` - Trajectory Snapshot Extraction

Extracts evenly-spaced snapshots from GCNCMC trajectories.

**Usage:**
```bash
./extract_snapshots.py output/protein_fragment_B0p50_*/
```

**Options:**
```bash
./extract_snapshots.py trajectory.dcd topology.pdb \
    --n-snapshots 200 \
    --start-fraction 0.75 \
    --output-dir snapshots
```

**Notes:**
- Automatically called by both GCNCMC scripts
- Can be used standalone for post-processing
- Default: 100 snapshots from second half of trajectory

---

## Quick Examples

### Complete Workflow: Fragment Parameterization to GCNCMC

```bash
cd /path/to/project/scripts

# Step 1: Parameterize your fragment
./parameterize_ligand.py benzene.sdf --resname BNZ --net-charge 0

# Step 2: Move files to project directories
mv benzene.pdb ../fragments/
mv benzene.xml ../templates/

# Step 3: Run GCNCMC simulation
./openmm_gcncmc_production.py \
    ../protein/lysozyme_solvated.pdb \
    ../fragments/benzene.pdb \
    ../templates/benzene.xml \
    --B 0.5 --nmoves 1000 --hmr
```

---

### Basic System Sampler Run

```bash
cd /path/to/project

./scripts/openmm_gcncmc_production.py \
    protein/lysozyme_solvated.pdb \
    fragments/benzene.pdb \
    templates/benzene.xml \
    --B 0.5 \
    --nmoves 1000 \
    --hmr \
    --protein-constraint flat_bottom
```

### Basic Sphere Sampler Run

```bash
cd /path/to/project

./scripts/openmm_gcncmc_sphere.py \
    protein/lysozyme_solvated.pdb \
    fragments/benzene.pdb \
    templates/benzene.xml \
    --B 0.5 \
    --sphere-centre 15.0 20.0 25.0 \
    --sphere-radius 10.0 \
    --nmoves 1000 \
    --hmr \
    --protein-constraint flat_bottom
```

### Using JSON Configuration

```bash
cd /path/to/project

# Copy example config
cp docs/example_config.json my_simulation.json

# Edit parameters
nano my_simulation.json

# Run
./scripts/openmm_gcncmc_production.py --json-config my_simulation.json
```

---

## Common Parameters

Both GCNCMC scripts share these parameters:

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--B`, `--adams-b` | Adams B value | 0.5 |
| `--nmoves` | Number of GCNCMC moves | 1000 |
| `--mdpermove` | MD steps between moves | 5000 |
| `--n-ghosts` | Number of ghost molecules | 50 |
| `--hmr` | Use hydrogen mass repartitioning | False |
| `--protein-constraint` | `zero_mass` or `flat_bottom` | None |
| `--checkpoint-interval` | Save checkpoint every N moves | 100 |
| `--extract-snapshots` | Extract trajectory snapshots | True |

See `--help` for complete parameter lists.

---

## Output Structure

Both scripts create timestamped output directories:

```
protein_fragment_B0p50_20250930_143052/
├── checkpoints/                   # Simulation checkpoints
│   └── *_restart_info.json       # For restarting
├── snapshots/                     # 100 trajectory snapshots
│   ├── snapshot_0001.pdb
│   ├── snapshot_0002.pdb
│   └── ...
├── *_final.pdb                   # Final structure
├── *_production.dcd              # Aligned trajectory
├── *_gcncmc.log                  # GCNCMC statistics
├── *_state.log                   # Energy, temperature, etc.
├── main.log                      # Main simulation log
└── results.json                  # JSON summary
```

---

## Script Comparison

| Feature | System Sampler | Sphere Sampler |
|---------|---------------|----------------|
| **Script** | `openmm_gcncmc_production.py` | `openmm_gcncmc_sphere.py` |
| **Sampling** | Entire box | Spherical region |
| **Best for** | Discovery | Characterization |
| **Extra params** | None | `--sphere-centre` or `--reference-atoms` |
| **Efficiency** | Lower | Higher (focused) |

See `../docs/SYSTEM_VS_SPHERE_SAMPLER.md` for detailed comparison.

---

## Getting Help

```bash
# System sampler help
./openmm_gcncmc_production.py --help

# Sphere sampler help
./openmm_gcncmc_sphere.py --help

# Extract snapshots help
./extract_snapshots.py --help
```

---

## Troubleshooting

### Import Errors

```bash
# Ensure grandlig environment is active
conda activate grandlig

# Verify installations
python -c "import openmm, openmmtools, grandlig; print('OK')"
```

### Low Acceptance Rate (<10%)

- Increase switching time: `--switching-time 2.0`
- Decrease B value: `--B 0.3`
- Increase equilibration: `--equil-time 5.0 --equil-moves 300`

### System Explosion

- Use protein constraints: `--protein-constraint zero_mass`
- Check force field parameters
- Verify input structures

### Very Few Fragments (N stays near 0)

For sphere sampler:
- Check sphere placement (may overlap protein)
- Increase sphere radius
- Adjust sphere center

---

## Documentation

Comprehensive documentation available in `../docs/`:

- **Quick Start**: `QUICK_START.txt`
- **User Guide**: `GCNCMC_USER_GUIDE.md`
- **Sphere Sampler**: `SPHERE_SAMPLER_QUICK_START.txt`
- **Comparison**: `SYSTEM_VS_SPHERE_SAMPLER.md`
- **Implementation**: `IMPLEMENTATION_SUMMARY.md`

---

## Version Information

All scripts are version 1.0.0

To check version:
```bash
./openmm_gcncmc_production.py --version
./openmm_gcncmc_sphere.py --version
```
