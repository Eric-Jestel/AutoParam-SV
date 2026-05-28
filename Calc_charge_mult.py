#!/usr/bin/env python3
"""
Calculate spin multiplicity (2S+1) and net charge from a SMILES string using autodE and RDKit/OpenBabel.
Writes results to '<label>_charge_mult.txt'.
"""

import sys

def calculate_multiplicity(label: str, smiles: str, radicals: int) -> int:
    """
    Create an autodE Molecule from the SMILES string and calculate its spin multiplicity.
    """
    import autode as ade
    from autode.smiles.smiles import calc_multiplicity

    # Create an autodE Molecule with the given name (label) and SMILES
    mol = ade.Molecule(name=label, smiles=smiles)
    # Calculate multiplicity (2S+1)
    mult = calc_multiplicity(mol,radicals)
    return mult

def calculate_charge(smiles: str):
    """
    Determine the net formal charge of a molecule given its SMILES.
    Tries RDKit first; if RDKit is not available, falls back to Open Babel (pybel).
    """
    try:
        # Try RDKit
        from rdkit import Chem
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError("RDKit failed to parse SMILES.")
        charge = Chem.GetFormalCharge(mol)  # total formal charge of the molecule:contentReference[oaicite:10]{index=10}
        n_radical_electrons = sum(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms())
        return charge, n_radical_electrons
    except ImportError:
        print("Import error")  # RDKit not installed, try Pybel
        sys.exit(1)

def main():
    if len(sys.argv) != 3:
        print("Usage: python calc_charge_mult.py <label> '<SMILES>'")
        sys.exit(1)

    label = sys.argv[1]
    smiles = sys.argv[2]

    try:
        charge,radicals = calculate_charge(smiles)
    except Exception as e:
        print(f"Error calculating charge: {e}")
        sys.exit(1)

    # Calculate multiplicity and charge
    try:
        multiplicity = calculate_multiplicity(label, smiles, radicals)
    except Exception as e:
        print(f"Error calculating multiplicity: {e}")
        sys.exit(1)

    

    # Write the results to <label>_charge_mult.txt
    output_filename = f"{label}_charge_mult.txt"
    with open(output_filename, "w") as f:
        f.write(f"{charge} {multiplicity}")

    print(f"Results written to {output_filename}")

if __name__ == "__main__":
    main()
