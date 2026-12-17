#!/usr/bin/env python3
"""
Sort Aryl_Halides.csv into aryl halides and heteroaryl halides.

Aryl halide: Contains halogen bonded to aromatic ring with NO heteroatoms in the ring
Heteroaryl halide: Contains halogen bonded to aromatic ring WITH heteroatoms in the ring

Usage:
    python sort_aryl_halides.py

The script will look for "Aryl_Halides.csv" in the current directory.
"""

import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
import os


def has_heteroatom_in_aromatic_ring(mol):
    """
    Check if molecule has any heteroatoms (N, O, S, etc.) in aromatic rings.
    
    Returns:
        bool: True if heteroatoms found in aromatic rings, False otherwise
    """
    if mol is None:
        return None
    
    # Get aromatic atoms
    aromatic_atoms = [atom for atom in mol.GetAtoms() if atom.GetIsAromatic()]
    
    # Check if any aromatic atom is a heteroatom (not C or H)
    for atom in aromatic_atoms:
        atomic_num = atom.GetAtomicNum()
        # Check for common heteroatoms: N(7), O(8), S(16), P(15), Se(34), etc.
        # Exclude C(6), H(1), and halogens which we want on the ring
        if atomic_num not in [1, 6]:  # Not H or C
            # If it's a halogen, we need to check if it's IN the ring or attached TO the ring
            if atomic_num in [9, 17, 35, 53]:  # F, Cl, Br, I
                # Halogens should be attachments, not part of the ring
                if atom.IsInRing():
                    # Halogen IN the ring - this is unusual but would be heteroaryl
                    return True
                # Halogen attached TO ring - doesn't count as heteroatom
                continue
            else:
                # This is a heteroatom (N, O, S, etc.) in aromatic system
                return True
    
    return False


def classify_halide(smiles, name):
    """
    Classify a halide as aryl or heteroaryl.
    
    Args:
        smiles: SMILES string
        name: Name of the compound
    
    Returns:
        dict with classification info
    """
    mol = Chem.MolFromSmiles(smiles)
    
    if mol is None:
        return {
            'name': name,
            'smiles': smiles,
            'category': 'invalid',
            'has_heteroatom': None,
            'has_halogen': False,
            'has_aromatic': False,
            'error': 'Could not parse SMILES'
        }
    
    # Check for halogen
    has_halogen = False
    halogen_types = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 9:
            has_halogen = True
            halogen_types.append('F')
        elif atom.GetAtomicNum() == 17:
            has_halogen = True
            halogen_types.append('Cl')
        elif atom.GetAtomicNum() == 35:
            has_halogen = True
            halogen_types.append('Br')
        elif atom.GetAtomicNum() == 53:
            has_halogen = True
            halogen_types.append('I')
    
    # Check for aromatic system
    has_aromatic = any(atom.GetIsAromatic() for atom in mol.GetAtoms())
    
    # Check for heteroatom in aromatic ring
    has_hetero = has_heteroatom_in_aromatic_ring(mol)
    
    # Determine category
    if not has_halogen:
        category = 'no_halogen'
    elif not has_aromatic:
        category = 'no_aromatic'
    elif has_hetero:
        category = 'heteroaryl_halide'
    else:
        category = 'aryl_halide'
    
    return {
        'name': name,
        'smiles': smiles,
        'category': category,
        'has_heteroatom': has_hetero,
        'has_halogen': has_halogen,
        'halogen_types': ', '.join(set(halogen_types)) if halogen_types else 'None',
        'has_aromatic': has_aromatic,
        'error': None
    }


def main():
    """Main function to sort Aryl_Halides.csv"""
    
    input_file = "Aryl_Halides.csv"
    
    # Check if file exists
    if not os.path.exists(input_file):
        print(f"Error: '{input_file}' not found in current directory")
        print(f"Current directory: {os.getcwd()}")
        print("\nPlease make sure 'Aryl_Halides.csv' is in the same folder as this script.")
        return
    
    # Read input file
    print(f"Reading input file: {input_file}")
    df = pd.read_csv(input_file)
    
    # Check required columns
    # Look for SMILES column (should be first one)
    smiles_col = 'SMILES'
    name_col = 'MOLPORTID'
    
    if smiles_col not in df.columns:
        print(f"Error: 'SMILES' column not found")
        print(f"Found columns: {list(df.columns)}")
        return
    
    if name_col not in df.columns:
        print(f"Error: 'MOLPORTID' column not found")
        print(f"Found columns: {list(df.columns)}")
        return
    
    print(f"Found {len(df)} molecules")
    print(f"Using columns: '{smiles_col}' and '{name_col}'")
    
    # Classify each molecule
    results = []
    for idx, row in df.iterrows():
        result = classify_halide(row[smiles_col], row[name_col])
        results.append(result)
        
        if (idx + 1) % 10 == 0:
            print(f"  Processed {idx + 1}/{len(df)} molecules...")
    
    # Create results dataframe
    results_df = pd.DataFrame(results)
    
    # Print summary
    print("\n" + "="*60)
    print("CLASSIFICATION SUMMARY")
    print("="*60)
    
    category_counts = results_df['category'].value_counts()
    for category, count in category_counts.items():
        print(f"  {category}: {count}")
    
    # Save aryl halides
    aryl_df = results_df[results_df['category'] == 'aryl_halide'][['name', 'smiles']]
    aryl_df.columns = ['MOLPORTID', 'SMILES']  # Rename to match input format
    output_aryl = 'aryl_halides_sorted.csv'
    aryl_df.to_csv(output_aryl, index=False)
    print(f"\n✓ Saved {len(aryl_df)} aryl halides to: {output_aryl}")
    
    # Save heteroaryl halides
    heteroaryl_df = results_df[results_df['category'] == 'heteroaryl_halide'][['name', 'smiles']]
    heteroaryl_df.columns = ['MOLPORTID', 'SMILES']  # Rename to match input format
    output_heteroaryl = 'heteroaryl_halides_sorted.csv'
    heteroaryl_df.to_csv(output_heteroaryl, index=False)
    print(f"✓ Saved {len(heteroaryl_df)} heteroaryl halides to: {output_heteroaryl}")
    
    # Save full report
    output_report = 'halide_classification_report.csv'
    results_df.to_csv(output_report, index=False)
    print(f"✓ Saved full classification report to: {output_report}")
    
    # Save other categories if any
    other_df = results_df[~results_df['category'].isin(['aryl_halide', 'heteroaryl_halide'])]
    if len(other_df) > 0:
        output_other = 'other_molecules.csv'
        other_df.to_csv(output_other, index=False)
        print(f"✓ Saved {len(other_df)} other molecules to: {output_other}")
    
    # Show examples
    print("\n" + "="*60)
    if len(aryl_df) > 0:
        print(f"Example ARYL halides (first 5):")
        for idx, row in aryl_df.head(5).iterrows():
            print(f"  - {row['MOLPORTID']}: {row['SMILES']}")
    
    if len(heteroaryl_df) > 0:
        print(f"\nExample HETEROARYL halides (first 5):")
        for idx, row in heteroaryl_df.head(5).iterrows():
            print(f"  - {row['MOLPORTID']}: {row['SMILES']}")
    
    print("\n" + "="*60)
    print("✓ Classification complete!")
    print("="*60)


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"\nError: {e}")
        import traceback
        traceback.print_exc()
    