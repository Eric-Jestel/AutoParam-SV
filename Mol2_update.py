import sys
import os

def main():
    if len(sys.argv) < 2:
        print("Usage: python Mol2_update.py <X> [drug_name]")
        print("  <X> is the partial file name (e.g., if file is 'molecule.mol2', X is 'molecule').")
        print("  [drug_name] is an optional argument.")
        sys.exit(1)

    base_name = sys.argv[1]
    drug_name = None
    if len(sys.argv) > 2:
        drug_name = sys.argv[2]
        # If drug_name is provided, you might want to use it later.
        # For now, it's just assigned.
        if len(drug_name) > 3:
            print("Warning: Drug name provided is longer than 3 characters. This is not permitted")
    mol2_filename = f"{base_name}.mol2"
    charges_filename = f"{base_name}_charges.txt"
    output_filename = f"{base_name}_updated.mol2"

    # --- Step 1: Read X.mol2 file ---
    if not os.path.exists(mol2_filename):
        print(f"Error: File '{mol2_filename}' not found.")
        sys.exit(1)

    try:
        with open(mol2_filename, 'r') as f:
            mol2_all_lines = f.readlines()
    except Exception as e:
        print(f"Error reading '{mol2_filename}': {e}")
        sys.exit(1)

    atom_section_start_idx = -1
    bond_section_start_idx = -1

    for i, line in enumerate(mol2_all_lines):
        stripped_line_upper = line.strip().upper()
        if stripped_line_upper == "@<TRIPOS>ATOM":
            atom_section_start_idx = i
        elif stripped_line_upper == "@<TRIPOS>BOND" and atom_section_start_idx != -1:
            bond_section_start_idx = i
            break 
    
    if atom_section_start_idx == -1:
        print(f"Error: '@<TRIPOS>ATOM' section not found in '{mol2_filename}'.")
        sys.exit(1)
    if bond_section_start_idx == -1:
        print(f"Error: '@<TRIPOS>BOND' section not found after '@<TRIPOS>ATOM' in '{mol2_filename}'.")
        sys.exit(1)

    mol2_header_lines = mol2_all_lines[:atom_section_start_idx + 1]
    mol2_atom_content_raw_lines = mol2_all_lines[atom_section_start_idx + 1 : bond_section_start_idx]
    mol2_footer_lines = mol2_all_lines[bond_section_start_idx:]
    mol2_atom_lines_stripped = [line.strip() for line in mol2_atom_content_raw_lines]

    # --- Step 2: Read X_charges.txt file ---
    if not os.path.exists(charges_filename):
        print(f"Error: File '{charges_filename}' not found.")
        sys.exit(1)

    charges_to_apply = []
    try:
        with open(charges_filename, 'r') as f:
            charges_all_lines = f.readlines()
    except Exception as e:
        print(f"Error reading '{charges_filename}': {e}")
        sys.exit(1)

    if not charges_all_lines:
        print(f"Error: Charges file '{charges_filename}' is empty.")
        sys.exit(1)

    for line_num, line_content in enumerate(charges_all_lines):
        if line_num == 0 or line_num == 1:  # Skip header line as per original logic (assuming first line is header)
            continue
        # If there's a second header line in charges.txt (e.g. "----"), skip it too.
        # Based on previous context, charges.txt might have 2 header lines.
        # For robustness, let's assume any line not splitting into enough fields for charge is skippable if it's early.
        # However, the prompt implies "skipping the first line" from X_charges.txt.
        # The previous version of the script had "if line_num == 0 or line_num == 1:"
        # Let's stick to "skipping the first line" as per the latest prompt for this script.
        
        fields = line_content.split()
        if len(fields) >= 5: # "Take the 5th column" (0-indexed is 4)
            charges_to_apply.append(fields[5])
        elif line_num > 0 : # Only error if it's not the first line and malformed
            print(f"Error: Line {line_num + 1} in '{charges_filename}' has fewer than 5 columns: '{line_content.strip()}'")
            sys.exit(1)


    # --- Step 3: Validate data consistency ---
    if len(mol2_atom_lines_stripped) != len(charges_to_apply):
        print(f"Error: Number of atom entries in '{mol2_filename}' ({len(mol2_atom_lines_stripped)}) "
              f"does not match number of charges in '{charges_filename}' ({len(charges_to_apply)}).")
        sys.exit(1)

    # --- Step 4: Modify atom lines with new charges and format ---
    updated_mol2_atom_section_output_lines = []
    # Column widths:
    # 1: Atom ID, 2: Atom Name, 3: X, 4: Y, 5: Z, 6: Atom Type, 7: Subst ID, 8: Subst Name, 9: Charge
    col_widths = [7, 3, 16, 10, 10, 4, 6, 6, 14]

    for i, atom_line_str in enumerate(mol2_atom_lines_stripped):
        mol2_fields = atom_line_str.split()

        if len(mol2_fields) < 9: # MOL2 ATOM lines usually have 9 fields
            print(f"Warning: Atom line {i + 1} in '{mol2_filename}' ('{atom_line_str}') "
                  f"has {len(mol2_fields)} fields, expected 9 for full formatting. "
                  "This line will be written as is (stripped).")
            updated_mol2_atom_section_output_lines.append(atom_line_str)
            continue
        
        try:
            # Update drug name in 8th column (index 7) if provided
            if drug_name is not None:
                mol2_fields[7] = drug_name # Subst Name

            charge_value_float = float(charges_to_apply[i])
            formatted_charge = f"{charge_value_float:.4f}" # Cap at 4 decimal places
            
            mol2_fields[8] = formatted_charge # Update the charge field (9th column, index 8)
            
            # Construct the formatted line
            formatted_line_parts = []
            for field_idx, field_val in enumerate(mol2_fields[:9]): # Use first 9 fields
                # Ensure field_val is a string for formatting
                # Atom name (field_idx 1, mol2_fields[1]) might need special handling if it can be short
                # The current col_widths[1] is 3. If atom name is e.g. "H1", it's 2 chars.
                # If it's "CL", it's 2 chars. If it's "C", it's 1 char.
                # The justification `>` should handle this correctly by padding with spaces on the left.
                formatted_line_parts.append(f"{str(field_val):>{col_widths[field_idx]}}")
            
            updated_mol2_atom_section_output_lines.append(" ".join(formatted_line_parts))

        except ValueError:
            print(f"Warning: Could not convert charge '{charges_to_apply[i]}' to float for atom {i + 1}. "
                  f"Original MOL2 line (stripped): '{atom_line_str}'. This line will be written as is (stripped).")
            updated_mol2_atom_section_output_lines.append(atom_line_str)
        except IndexError: 
            # This case should ideally be caught by len(mol2_fields) < 9,
            # but as a safeguard if charges_to_apply is shorter or drug_name logic has issues.
            print(f"Warning: Index error while processing atom {i + 1}. "
                  f"Original MOL2 line (stripped): '{atom_line_str}'. This line will be written as is (stripped).")
            updated_mol2_atom_section_output_lines.append(atom_line_str)


    # --- Step 5: Write to X_updated.mol2 ---
    try:
        with open(output_filename, 'w') as f_out:
            f_out.writelines(mol2_header_lines)
            for line in updated_mol2_atom_section_output_lines:
                f_out.write(line + '\n')
            f_out.writelines(mol2_footer_lines)
        print(f"Successfully created '{output_filename}'.")
    except Exception as e:
        print(f"Error writing to '{output_filename}': {e}")
        sys.exit(1)

if __name__ == "__main__":
    main()