# Protein PDB Files

Place your **solvated** protein PDB files here.

## Requirements

 Protein must be **pre-solvated** in a water box
 Periodic box vectors must be defined in PDB
 Use TIP3P water model (or compatible)
 Neutralize system with ions if needed

## Example Preparation (Using OpenMM)

```python
from openmm.app import *
from openmm import *

# Load protein
pdb = PDBFile('protein.pdb')

# Add water box
modeller = Modeller(pdb.topology, pdb.positions)
forcefield = ForceField('amber14-all.xml', 'amber14/tip3p.xml')

# Solvate with padding
modeller.addSolvent(forcefield, padding=1.0*nanometers)

# Save solvated system
PDBFile.writeFile(modeller.topology, modeller.positions,
                  open('protein_solvated.pdb', 'w'))
```

## File Naming Convention

Recommended: `{protein_name}.pdb`

Examples:
- `lysozyme.pdb`

## Notes

- Box size should be large enough that protein + 1nm padding fits comfortably
- Typical box size: 6-10 nm per side
- Water molecules will be present during GCNCMC simulation
- Fragments will be inserted in addition to existing water
