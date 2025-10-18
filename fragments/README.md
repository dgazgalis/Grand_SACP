# Fragment PDB Files

Place your fragment molecule PDB files here.

## Requirements

✓ Single molecule per file
✓ Proper atom naming (matching force field)
✓ Correct residue name (will be used in simulations)
✓ Reasonable 3D geometry

## Fragment Examples

Common fragments for GCMC studies:
- **Benzene** (`benzene.pdb`)
- **Methanol** (`methanol.pdb`)
- **Acetonitrile** (`acetonitrile.pdb`)
- **Isopropanol** (`isopropanol.pdb`)
- **Custom fragments** (your molecules of interest)

## Creating Fragment PDB Files

### Using RDKit/OpenBabel

```python
from rdkit import Chem
from rdkit.Chem import AllChem

# Create molecule from SMILES
mol = Chem.MolFromSmiles('c1ccccc1')  # benzene
mol = Chem.AddHs(mol)

# Generate 3D coordinates
AllChem.EmbedMolecule(mol)
AllChem.UFFOptimizeMolecule(mol)

# Write PDB
Chem.MolToPDBFile(mol, 'benzene.pdb')
```

### Using Avogadro

1. Draw molecule
2. Extensions → Optimize Geometry
3. File → Save As → benzene.pdb

## Important Notes

### Residue Naming

The residue name in the PDB file **must match** the force field XML:
- PDB: `HETATM    1  C1  BNZ     1      ...`
- XML: `<Residue name="BNZ">`

### Atom Naming

Atom names **must match** force field XML:
- PDB: `HETATM    1  C1  BNZ  ...`
- XML: `<Atom name="C1" ...>`

### Typical Workflow

1. Create fragment PDB file
2. Create matching force field XML (see `../templates/`)
3. Test with short GCNCMC run
4. Check acceptance rates (20-40% is good)

## File Naming Convention

Recommended: `{fragment_name}.pdb`

Examples:
- `benzene.pdb`
- `methanol.pdb`
- `fragment_001.pdb`

## Testing Fragments

Quick test run:
```bash
python ../../openmm_gcncmc_production.py \
    ../protein/lysozyme_solvated.pdb \
    benzene.pdb \
    ../templates/benzene.xml \
    --B 0.5 --nmoves 100
```

Check acceptance rate in logs - aim for 20-40%.
