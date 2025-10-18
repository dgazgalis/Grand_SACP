# System Sampler vs Sphere Sampler Comparison

## Overview

This document compares the two GCNCMC fragment insertion scripts.

## Quick Reference

| Feature | System Sampler | Sphere Sampler |
|---------|---------------|----------------|
| **Script** | `openmm_gcncmc_production.py` | `openmm_gcncmc_sphere.py` |
| **Sampler Class** | `NonequilibriumGCMCSystemSampler` | `NonequilibriumGCMCSphereSampler` |
| **Sampling Region** | Entire simulation box | Defined spherical region |
| **Use Case** | Discovering binding sites | Studying known binding sites |
| **Computational Cost** | Higher (samples everywhere) | Lower (focused sampling) |
| **Required Parameters** | None (beyond basic) | Sphere center + radius |

## Detailed Comparison

### System Sampler (`openmm_gcncmc_production.py`)

**What it does:**
- Attempts to insert/delete fragments **anywhere in the simulation box**
- Samples the entire system uniformly (subject to energetics)
- Ghost molecules can be placed anywhere

**Advantages:**
- ✓ No need to know binding site location
- ✓ Can discover multiple binding sites
- ✓ Unbiased exploration of protein surface
- ✓ Good for initial screening
- ✓ Simpler to set up (fewer parameters)

**Disadvantages:**
- ✗ More computational waste (insertions in bulk solvent)
- ✗ Slower convergence for specific sites
- ✗ Harder to accumulate statistics for specific regions

**When to use:**
- Initial fragment screening
- Discovering cryptic or allosteric sites
- No prior knowledge of binding location
- Exploring multiple sites simultaneously
- Full surface mapping

**Basic usage:**
```bash
python openmm_gcncmc_production.py protein.pdb fragment.pdb fragment.xml --B 0.5
```

### Sphere Sampler (`openmm_gcncmc_sphere.py`)

**What it does:**
- Attempts to insert/delete fragments **only within a spherical region**
- Focuses sampling on specific region of interest
- Ghost molecules constrained to sphere

**Advantages:**
- ✓ Focused sampling on binding site
- ✓ Faster convergence for site occupancy
- ✓ Less computational waste
- ✓ Better statistics for specific region
- ✓ Can follow moving target (reference atoms)

**Disadvantages:**
- ✗ Requires knowledge of binding site location
- ✗ Won't discover sites outside sphere
- ✗ More parameters to set
- ✗ Risk of missing important interactions if sphere too small

**When to use:**
- Known binding site exists
- Follow-up after system sampler screen
- Detailed binding site characterization
- Limited computational resources
- Need high statistics for specific site

**Basic usage (fixed center):**
```bash
python openmm_gcncmc_sphere.py protein.pdb fragment.pdb fragment.xml \
    --B 0.5 --sphere-centre 15.0 20.0 25.0 --sphere-radius 10.0
```

**Basic usage (dynamic center):**
```bash
python openmm_gcncmc_sphere.py protein.pdb fragment.pdb fragment.xml \
    --B 0.5 --reference-atoms '[{"name": "CA", "resname": "LIG", "resid": "123"}]' \
    --sphere-radius 10.0
```

## Parameter Comparison

### Shared Parameters

Both scripts share these parameters:

```bash
--B 0.5                          # Adams B value
--n-ghosts 50                    # Number of ghost molecules
--switching-time 1.0             # NCMC switching time (ps)
--n-prop 50                      # Propagation steps per perturbation
--nmoves 2000                    # Number of GCNCMC moves
--mdpermove 5000                 # MD steps between moves
--equil-time 2.0                 # MD equilibration time (ns)
--equil-moves 150                # GCNCMC equilibration moves
--target-temp 298.0              # Temperature (K)
--timestep 2.0                   # Timestep (fs)
--friction-coeff 1.0             # Langevin friction (ps^-1)
--hmr                            # Hydrogen mass repartitioning
--protein-constraint {zero_mass,flat_bottom}
--fb-force-constant 10.0         # Flat-bottom k (kcal/mol/A^2)
--fb-radius 1.5                  # Flat-bottom r0 (A)
--checkpoint-interval 100        # Save checkpoint frequency
--extract-snapshots              # Extract trajectory snapshots
--n-snapshots 100                # Number of snapshots to extract
```

### Sphere-Specific Parameters

Only sphere sampler has these:

```bash
--sphere-radius 5.0              # Sphere radius in Angstroms
--sphere-centre X Y Z            # Fixed sphere center coordinates
--reference-atoms JSON           # Dynamic sphere center from atoms
```

## Output Comparison

Both scripts produce **identical output structure**:

```
protein_fragment_B0p50_20250930_143052/
├── checkpoints/
│   └── *_restart_info.json
├── snapshots/
│   └── snapshot_*.pdb
├── *_final.pdb
├── *_production.dcd
├── *_gcncmc.log
├── *_state.log
├── main.log
└── results.json
```

The only difference is in the **content** of trajectories and logs:
- System sampler: fragments appear throughout system
- Sphere sampler: fragments only appear within sphere

## Performance Comparison

### Acceptance Rates

Sphere sampler may have **different acceptance rates** than system sampler:

- **Smaller sphere** → Lower acceptance (less space)
- **Larger sphere** → Similar to system sampler
- **Sphere overlapping protein** → Much lower acceptance (steric clashes)

### Computational Cost

Per move:
- **System sampler**: Slightly more expensive (larger sampling volume)
- **Sphere sampler**: Slightly less expensive (constrained sampling)

Difference is typically **small** (~5-10% depending on system size).

### Convergence

For binding site occupancy:
- **Sphere sampler**: Faster convergence (focused sampling)
- **System sampler**: Slower convergence (diluted by bulk sampling)

## Workflow Recommendations

### Discovery Workflow

1. **Run system sampler** first (1000-2000 moves)
2. **Analyze** fragment occupancy map
3. **Identify** high-occupancy regions
4. **Run sphere sampler** on interesting sites for detailed characterization

### Known Site Workflow

1. **Start with sphere sampler** directly
2. Use **reference atoms** if site moves
3. Compare multiple B values or radii

### Comparison Workflow

1. **Run both** system and sphere samplers
2. Compare fragment distributions
3. Validate sphere results against system-wide exploration

## Example: Binding Site Study

### Step 1: Initial Screening (System Sampler)

```bash
python openmm_gcncmc_production.py \
    protein.pdb benzene.pdb benzene.xml \
    --B 0.5 --nmoves 1000
```

**Result**: Fragments bind at positions A, B, and C

### Step 2: Detailed Site A Study (Sphere Sampler)

```bash
python openmm_gcncmc_sphere.py \
    protein.pdb benzene.pdb benzene.xml \
    --B 0.5 --nmoves 2000 \
    --sphere-centre 15.0 20.0 25.0 \
    --sphere-radius 10.0
```

**Result**: High-resolution occupancy map of site A

### Step 3: Compare Site A vs Site B

```bash
# Site A
python openmm_gcncmc_sphere.py ... --sphere-centre 15.0 20.0 25.0

# Site B
python openmm_gcncmc_sphere.py ... --sphere-centre 30.0 35.0 40.0
```

**Result**: Quantitative comparison of site preferences

## Code Differences

The main code difference is the sampler initialization:

### System Sampler
```python
ncmc_mover = grand.samplers.NonequilibriumGCMCSystemSampler(
    system=system,
    topology=pdb.topology,
    temperature=temperature,
    integrator=integrator,
    adams=params['adams_b'],
    # ... other params
)
```

### Sphere Sampler
```python
ncmc_mover = grand.samplers.NonequilibriumGCMCSphereSampler(
    system=system,
    topology=pdb.topology,
    temperature=temperature,
    integrator=integrator,
    adams=params['adams_b'],
    sphereRadius=sphere_radius,
    sphereCentre=sphere_centre,      # or
    referenceAtoms=reference_atoms,  # alternative
    # ... other params
)
```

## Summary Table

| Consideration | System Sampler | Sphere Sampler |
|--------------|----------------|----------------|
| **Setup difficulty** | Easy | Moderate |
| **For discovery** | ⭐⭐⭐⭐⭐ | ⭐⭐ |
| **For characterization** | ⭐⭐⭐ | ⭐⭐⭐⭐⭐ |
| **Computational efficiency** | ⭐⭐⭐ | ⭐⭐⭐⭐ |
| **Site convergence** | ⭐⭐⭐ | ⭐⭐⭐⭐⭐ |
| **Flexibility** | ⭐⭐⭐⭐⭐ | ⭐⭐⭐ |

## Quick Decision Tree

```
Do you know where the binding site is?
├─ NO  → Use System Sampler (openmm_gcncmc_production.py)
│        - Discover sites
│        - Screen multiple locations
│
└─ YES → Use Sphere Sampler (openmm_gcncmc_sphere.py)
         - Detailed characterization
         - Better statistics
         - Faster convergence
```

## Documentation Files

- **System Sampler**: `QUICK_START.txt`, `GCNCMC_USER_GUIDE.md`
- **Sphere Sampler**: `SPHERE_SAMPLER_QUICK_START.txt`
- **This document**: `SYSTEM_VS_SPHERE_SAMPLER.md`
