# Fragment Force Field XML Files

Place your fragment force field XML files here.

## Requirements

✓ OpenMM-compatible XML format
✓ Residue name matches fragment PDB
✓ Atom names match fragment PDB
✓ Complete bonded and nonbonded parameters

## XML File Structure

```xml
<ForceField>
  <AtomTypes>
    <Type name="ca" class="CA" element="C" mass="12.01"/>
    <Type name="ha" class="HA" element="H" mass="1.008"/>
  </AtomTypes>

  <Residues>
    <Residue name="BNZ">
      <Atom name="C1" type="ca"/>
      <Atom name="C2" type="ca"/>
      <!-- ... -->
      <Bond atomName1="C1" atomName2="C2"/>
      <!-- ... -->
    </Residue>
  </Residues>

  <HarmonicBondForce>
    <Bond class1="CA" class2="CA" length="0.140" k="392459.2"/>
    <!-- ... -->
  </HarmonicBondForce>

  <HarmonicAngleForce>
    <Angle class1="CA" class2="CA" class3="CA" angle="2.094" k="527.184"/>
    <!-- ... -->
  </HarmonicAngleForce>

  <PeriodicTorsionForce>
    <Proper class1="CA" class2="CA" class3="CA" class4="CA"
            periodicity1="2" phase1="3.141" k1="15.167"/>
    <!-- ... -->
  </PeriodicTorsionForce>

  <NonbondedForce coulomb14scale="0.833333" lj14scale="0.5">
    <Atom type="ca" charge="0.0" sigma="0.339967" epsilon="0.359824"/>
    <Atom type="ha" charge="0.0" sigma="0.259964" epsilon="0.062760"/>
  </NonbondedForce>

</ForceField>
```

## Creating Fragment Force Fields

### Method 1: Using the Parameterization Script (Recommended)

The easiest way is to use the included `parameterize_ligand.py` script:

```bash
cd ../scripts

# Parameterize from SDF file
./parameterize_ligand.py fragment.sdf --resname BNZ --net-charge 0

# Move outputs to project directories
mv fragment.pdb ../fragments/
mv fragment.xml ../templates/
```

**Advantages:**
- Automated workflow
- Handles all AmberTools steps
- Generates both PDB and XML files
- Proper atom naming and types
- AM1-BCC charges automatically

**Requirements:**
- AmberTools installed (antechamber, parmchk2, tleap)
- ParmEd installed
- Input file in SDF or MOL format

See `../scripts/README.md` for detailed usage.

---

### Method 2: Manual AmberTools Workflow

```bash
# Use antechamber to assign GAFF parameters
antechamber -i benzene.pdb -fi pdb -o benzene.mol2 -fo mol2 \
            -c bcc -s 2 -nc 0

# Generate force field parameters
parmchk2 -i benzene.mol2 -f mol2 -o benzene.frcmod

# Create AMBER parameter files
tleap -f create_params.in

# Convert to OpenMM XML using ParmEd
parmed.py -i convert_to_xml.parmed
```

### Method 3: Using Open Force Field Toolkit

```python
from openff.toolkit.topology import Molecule, Topology
from openff.toolkit.typing.engines.smirnoff import ForceField

# Create molecule from SMILES
molecule = Molecule.from_smiles('c1ccccc1')
molecule.generate_conformers(n_conformers=1)

# Load force field
forcefield = ForceField('openff-2.0.0.offxml')

# Create topology and parameterize
topology = Topology.from_molecules([molecule])
openmm_system = forcefield.create_openmm_system(topology)

# Export to XML (requires additional steps)
```

### Method 4: Manual Creation

For simple molecules, you can manually create XML files using standard force field parameters (GAFF, OPLS, etc.)

## Important Considerations

### Partial Charges

Ensure proper partial charges are assigned:
- **AM1-BCC** (recommended for GAFF)
- **RESP** (for AMBER ff)
- **CM5** (for Open Force Field)

### Residue Name Consistency

```
Fragment PDB:  HETATM    1  C1  BNZ     1  ...
Template XML:  <Residue name="BNZ">
```

These **must match exactly** (case-sensitive).

### Atom Name Consistency

```
Fragment PDB:  HETATM    1  C1  BNZ  ...
Template XML:  <Atom name="C1" type="ca"/>
```

### Force Field Compatibility

If using AMBER protein force field, use GAFF for fragments:
- Protein: `amber14-all.xml`
- Solvent: `amber14/tip3p.xml`
- Fragments: GAFF-based XML

## Testing Force Fields

### Quick Validation

```bash
# Test fragment in isolation
python -c "
from openmm.app import *
from openmm import *
ff = ForceField('benzene.xml')
pdb = PDBFile('benzene.pdb')
system = ff.createSystem(pdb.topology)
print('Force field loaded successfully')
"
```

### Full System Test

```bash
# Short GCNCMC run
python ../../openmm_gcncmc_production.py \
    ../protein/protein_solvated.pdb \
    ../fragments/benzene.pdb \
    benzene.xml \
    --B 0.5 --nmoves 100
```

Check for:
- No errors during system creation
- Reasonable energies in logs
- Acceptance rate 20-40%

## File Naming Convention

Recommended: `{fragment_name}.xml`

Examples:
- `benzene.xml`
- `methanol.xml`
- `fragment_001.xml`

Names should match corresponding PDB files in `../fragments/`.

## Common Issues

### "No template found for residue"
→ Residue name in PDB doesn't match XML

### "Unknown atom type"
→ Atom name in PDB not defined in XML

### Very low acceptance rate (<5%)
→ Check partial charges and vdW parameters
→ Fragment may be too large or have bad geometry

### System explosion
→ Check bond/angle/torsion parameters
→ Verify nonbonded parameters reasonable

## Resources

- **GAFF**: AmberTools documentation
- **OpenFF**: https://openforcefield.org/
- **OpenMM**: http://docs.openmm.org/latest/userguide/application/05_creating_ffs.html
- **ParmEd**: https://parmed.github.io/ParmEd/html/index.html
