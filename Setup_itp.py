import os
import math
import argparse # Added for command-line arguments
import copy # Added for deepcopy
from typing import Dict, List, Tuple

def parse_itp_file(filepath: str) -> Dict[str, List[List[str]]]:
    """
    Parses an ITP file and extracts data from its sections.
    Ignores content to the right of a semicolon.
    Splits each data line into columns based on whitespace.
    Concatenates data if a section directive appears multiple times.
    """
    sections: Dict[str, List[List[str]]] = {}
    current_section_name: str = ""
    current_section_data_for_this_occurrence: List[List[str]] = [] 

    try:
        with open(filepath, 'r') as f:
            for line in f:
                comment_pos = line.find(';')
                if comment_pos != -1:
                    line_content = line[:comment_pos]
                else:
                    line_content = line
                
                stripped_line = line_content.strip()

                if not stripped_line:
                    continue

                if stripped_line.startswith('[') and stripped_line.endswith(']'):
                    # Process data accumulated for the *previous* section block
                    if current_section_name and current_section_data_for_this_occurrence:
                        if current_section_name in sections:
                            sections[current_section_name].extend(current_section_data_for_this_occurrence)
                        else:
                            sections[current_section_name] = current_section_data_for_this_occurrence
                    
                    current_section_name = stripped_line[1:-1].strip()
                    current_section_data_for_this_occurrence = [] # Reset for the new block
                elif current_section_name: # Data line for current_section_name
                    columns = stripped_line.split()
                    if columns:
                        current_section_data_for_this_occurrence.append(columns)
        
        # After loop, process the very last section block
        if current_section_name and current_section_data_for_this_occurrence:
            if current_section_name in sections:
                sections[current_section_name].extend(current_section_data_for_this_occurrence)
            else:
                sections[current_section_name] = current_section_data_for_this_occurrence
            
    except FileNotFoundError:
        print(f"Error: File not found at {filepath}")
        return {}
    except Exception as e:
        print(f"An error occurred while parsing {filepath}: {e}")
        return {}

    return sections

# --- Element Definitions ---
ELEMENT_SYMBOLS: Dict[int, str] = {
    1: "H", 2: "HE", 3: "LI", 4: "BE", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F",
    10: "NE", 11: "NA", 12: "MG", 13: "AL", 14: "SI", 15: "P", 16: "S", 17: "CL",
    18: "AR", 19: "K", 20: "CA", 21: "SC", 22: "TI", 23: "V", 24: "CR", 25: "MN",
    26: "FE", 27: "CO", 28: "NI", 29: "CU", 30: "ZN", 31: "GA", 32: "GE", 33: "AS",
    34: "SE", 35: "BR", 36: "KR", 37: "RB", 38: "SR", 39: "Y", 40: "ZR", 41: "NB",
    42: "MO", 43: "TC", 44: "RU", 45: "RH", 46: "PD", 47: "AG", 48: "CD", 49: "IN",
    50: "SN", 51: "SB", 52: "TE", 53: "I", 54: "XE", 55: "CS",
    0: "DUMMY"
}

def get_element_from_atomtype_name(atomtype_name: str) -> str: # Renamed for clarity
    if not atomtype_name:
        return ""
    return atomtype_name[0].upper()

def convert_atom_parameters(
    target_itp_data: Dict[str, List[List[str]]], 
    reference_itp_data: Dict[str, List[List[str]]]
) -> Tuple[Dict[str, List[List[str]]], Dict[str, str]]:
    if "atomtypes" not in target_itp_data or "atomtypes" not in reference_itp_data:
        print("Error: [ atomtypes ] section missing in one of the ITP files.")
        return target_itp_data, {}

    target_atomtypes_section = target_itp_data["atomtypes"]
    ref_atomtypes_section = reference_itp_data["atomtypes"]
    atomtype_name_map: Dict[str, str] = {}

    TARGET_NAME, TARGET_BOND_TYPE, TARGET_MASS, TARGET_CHARGE, TARGET_PTYPE, TARGET_SIGMA, TARGET_EPSILON = 0, 1, 2, 3, 4, 5, 6
    REF_NAME, REF_AT_NUM, REF_MASS, REF_CHARGE, REF_PTYPE, REF_SIGMA, REF_EPSILON = 0, 1, 2, 3, 4, 5, 6

    for target_atomtype_line in target_atomtypes_section:
        if len(target_atomtype_line) <= max(TARGET_SIGMA, TARGET_EPSILON):
            print(f"Skipping malformed target atomtype line: {target_atomtype_line}")
            continue

        original_target_name = target_atomtype_line[TARGET_NAME]
        try:
            target_sigma = float(target_atomtype_line[TARGET_SIGMA])
            target_epsilon = float(target_atomtype_line[TARGET_EPSILON])
        except ValueError:
            print(f"Warning: Could not parse sigma/epsilon for target atomtype {original_target_name}. Skipping.")
            continue
        
        target_element = get_element_from_atomtype_name(original_target_name)
        if not target_element:
            print(f"Warning: Could not determine element for target atomtype {original_target_name}. Skipping.")
            continue

        candidate_ref_matches = []
        for ref_atomtype_line in ref_atomtypes_section:
            if len(ref_atomtype_line) <= max(REF_AT_NUM, REF_SIGMA, REF_EPSILON):
                continue
            try:
                ref_at_num = int(ref_atomtype_line[REF_AT_NUM])
                ref_element_symbol = ELEMENT_SYMBOLS.get(ref_at_num)
                ref_current_sigma = float(ref_atomtype_line[REF_SIGMA])
                ref_current_epsilon = float(ref_atomtype_line[REF_EPSILON])

                if ref_element_symbol == target_element:
                    candidate_ref_matches.append({
                        "line": ref_atomtype_line,
                        "sigma": ref_current_sigma,
                        "epsilon": ref_current_epsilon
                    })
            except (ValueError, IndexError):
                continue

        if not candidate_ref_matches:
            raise ValueError(f"Error: No matching element '{target_element}' found in reference ITP for target atomtype '{original_target_name}'.")

        best_match_ref_info = None
        min_distance = float('inf')
        multiple_best_matches_flag = False

        for candidate in candidate_ref_matches:
            distance = math.sqrt(
                (target_sigma - candidate["sigma"])**2 + 
                (target_epsilon - candidate["epsilon"])**2
            )
            if abs(distance - min_distance) < 1e-9:
                multiple_best_matches_flag = True
                 # Keep the first one if distances are effectively equal
                if best_match_ref_info is None: # Ensure best_match_ref_info is set if it's the first one
                    best_match_ref_info = candidate
            elif distance < min_distance:
                min_distance = distance
                best_match_ref_info = candidate
                multiple_best_matches_flag = False # Reset flag if a new unique minimum is found
        
        if multiple_best_matches_flag and best_match_ref_info: # Check if best_match_ref_info is not None
            print(f"Warning: Multiple reference atomtypes found with the same minimal distance for target atomtype '{original_target_name}'. Using: {best_match_ref_info['line'][REF_NAME]}.")
        
        if not best_match_ref_info:
             print(f"Warning: No suitable reference match found for target atomtype '{original_target_name}' despite element match. Skipping update.")
             continue

        matched_ref_line = best_match_ref_info["line"]
        new_name = matched_ref_line[REF_NAME]
        new_mass = matched_ref_line[REF_MASS]
        new_sigma_val = matched_ref_line[REF_SIGMA]
        new_epsilon_val = matched_ref_line[REF_EPSILON]

        print(f"Mapping target '{original_target_name}' to ref '{new_name}' (Mass:{new_mass}, Sigma:{new_sigma_val}, Eps:{new_epsilon_val}), Dist:{min_distance:.3e}")

        atomtype_name_map[original_target_name] = new_name
        target_atomtype_line[TARGET_NAME] = new_name
        target_atomtype_line[TARGET_BOND_TYPE] = new_name 
        target_atomtype_line[TARGET_MASS] = new_mass
        target_atomtype_line[TARGET_SIGMA] = new_sigma_val
        target_atomtype_line[TARGET_EPSILON] = new_epsilon_val

    if "atoms" in target_itp_data:
        target_atoms_section = target_itp_data["atoms"]
        ATOM_TYPE_COL = 1
        for atom_line in target_atoms_section:
            if len(atom_line) > ATOM_TYPE_COL:
                original_atom_section_type = atom_line[ATOM_TYPE_COL]
                if original_atom_section_type in atomtype_name_map:
                    atom_line[ATOM_TYPE_COL] = atomtype_name_map[original_atom_section_type]
    else:
        print("Warning: [ atoms ] section not found in target ITP. Cannot update atom types in it.")

    return target_itp_data, atomtype_name_map

def write_itp_file(output_filepath: str, 
                   data_to_write: Dict[str, List[List[str]]], 
                   original_itp_filepath: str):
    """
    Writes the modified ITP data to a new file, preserving original structure and comments.
    """
    try:
        with open(original_itp_filepath, 'r') as f_orig:
            original_lines = f_orig.readlines()
    except FileNotFoundError:
        print(f"Error: Original ITP file not found at {original_itp_filepath} for writing.")
        return

    with open(output_filepath, 'w') as outfile:
        current_section_from_original = None
        # Flag to indicate if the data for current_section_from_original has been dumped from data_to_write
        data_for_current_original_section_dumped = False 

        for original_line_content in original_lines:
            stripped_original_line = original_line_content.strip()

            if stripped_original_line.startswith('[') and stripped_original_line.endswith(']'):
                section_name = stripped_original_line[1:-1].strip()
                outfile.write(original_line_content) # Write the original section header

                current_section_from_original = section_name
                data_for_current_original_section_dumped = False # Reset for new section

                if current_section_from_original in data_to_write:
                    # This section's data is in our modified data. Write it.
                    if current_section_from_original == "atomtypes":
                        outfile.write(";name      bond_type mass     charge   ptype  sigma          epsilon\n")
                    elif current_section_from_original == "atoms":
                        outfile.write(";   nr       type   resi res  atom   cgnr   charge         mass\n")
                    elif current_section_from_original == "bonds":
                        outfile.write(";   ai     aj funct   r             k\n")
                    elif current_section_from_original == "pairs":
                        outfile.write(";   ai     aj    funct\n")
                    elif current_section_from_original == "angles":
                        outfile.write(";   ai     aj     ak    funct   theta         cth\n")
                    elif current_section_from_original == "dihedrals": # For combined dihedrals
                        outfile.write(";    i      j      k      l   func        params...\n")


                    for data_row_parts in data_to_write[current_section_from_original]:
                        if current_section_from_original == "atomtypes":
                            if len(data_row_parts) >= 7: # name, bond_type, mass, charge, ptype, sigma, epsilon
                                formatted_line = f"{data_row_parts[0]:<10} {data_row_parts[1]:<10} {data_row_parts[2]:<9} {data_row_parts[3]:<8} {data_row_parts[4]:<5} {data_row_parts[5]:<14} {data_row_parts[6]:<14}\n"
                                outfile.write(formatted_line)
                            else: outfile.write("  ".join(data_row_parts) + "\n")
                        elif current_section_from_original == "atoms":
                            if len(data_row_parts) >= 8: # nr, type, resi, res, atom, cgnr, charge, mass
                                formatted_line = f"{data_row_parts[0]:>6} {data_row_parts[1]:<8} {data_row_parts[2]:>4} {data_row_parts[3]:<4} {data_row_parts[4]:<6} {data_row_parts[5]:>4} {data_row_parts[6]:>14} {data_row_parts[7]:>14}\n"
                                outfile.write(formatted_line)
                            else: outfile.write("  ".join(data_row_parts) + "\n")
                        elif current_section_from_original == "bonds":
                            if len(data_row_parts) >= 3: # ai, aj, funct ...
                                line = f"{data_row_parts[0]:>6} {data_row_parts[1]:>6} {data_row_parts[2]:>3}"
                                for i in range(3, len(data_row_parts)): line += f"  {data_row_parts[i]:<12}"
                                outfile.write(line + "\n")
                            else: outfile.write("  ".join(data_row_parts) + "\n")
                        elif current_section_from_original == "pairs":
                             if len(data_row_parts) >= 3: # ai, aj, funct
                                outfile.write(f"{data_row_parts[0]:>6} {data_row_parts[1]:>6} {data_row_parts[2]:>3}\n")
                             else: outfile.write("  ".join(data_row_parts) + "\n")
                        elif current_section_from_original == "angles":
                            if len(data_row_parts) >= 4: # ai, aj, ak, funct ...
                                line = f"{data_row_parts[0]:>6} {data_row_parts[1]:>6} {data_row_parts[2]:>6} {data_row_parts[3]:>3}"
                                for i in range(4, len(data_row_parts)): line += f"  {data_row_parts[i]:<12}"
                                outfile.write(line + "\n")
                            else: outfile.write("  ".join(data_row_parts) + "\n")
                        elif current_section_from_original == "dihedrals":
                            if len(data_row_parts) >= 5: # i, j, k, l, func ...
                                line = f"{data_row_parts[0]:>6} {data_row_parts[1]:>6} {data_row_parts[2]:>6} {data_row_parts[3]:>6} {data_row_parts[4]:>3}"
                                for i in range(5, len(data_row_parts)): line += f"  {data_row_parts[i]:>12}" #rjust for numbers
                                outfile.write(line + "\n")
                            else: outfile.write("  ".join(data_row_parts) + "\n")
                        else:
                            outfile.write("  ".join(data_row_parts) + "\n")
                    
                    data_for_current_original_section_dumped = True 
            
            elif data_for_current_original_section_dumped:
                # We are in a section whose data has been replaced. Skip original data lines.
                continue
            
            else:
                # This line is not a section header, and we are not skipping original data.
                # So, it's a comment, blank line, or data from an unmodified section. Write it.
                outfile.write(original_line_content)
        
    print(f"\nModified ITP data written to: {output_filepath}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Convert atomtypes in a GROMACS ITP file based on a reference ITP file.")
    parser.add_argument("molecule_id", help="The identifier for the molecule (e.g., C3, D4), used to construct file paths.")
    args = parser.parse_args()

    molecule_id = args.molecule_id

    # Construct file paths based on the molecule_id
    # Assumes script is run from within the specific molecule's directory (e.g., .../C3/)
    target_itp_filepath = os.path.join(f"{molecule_id}_updated.acpype", f"{molecule_id}_updated_GMX.itp")
    reference_itp_filepath = os.path.join("..", "ions.ff", "fdb-3p4-nonbonded-BB.itp")
    output_itp_filepath = f"{molecule_id}_GMX.itp" # Output in the current directory

    print(f"Processing molecule ID: {molecule_id}")
    print(f"Target ITP file: {target_itp_filepath}")
    print(f"Reference ITP file: {reference_itp_filepath}")
    print(f"Output ITP file: {output_itp_filepath}")

    if not os.path.exists(target_itp_filepath):
        print(f"Error: Target ITP file not found at '{target_itp_filepath}'. Make sure you are in the correct directory (e.g., .../{molecule_id}/) and the file exists.")
        exit()
    if not os.path.exists(reference_itp_filepath):
        print(f"Error: Reference ITP file not found at '{reference_itp_filepath}'. Check the path relative to your current directory.")
        exit()


    print(f"\nParsing target file: {target_itp_filepath}")
    target_data_parsed = parse_itp_file(target_itp_filepath)
    if not target_data_parsed:
        print(f"Failed to parse {target_itp_filepath}. Exiting.")
        exit()

    print(f"Parsing reference file: {reference_itp_filepath}")
    reference_data_parsed = parse_itp_file(reference_itp_filepath)
    if not reference_data_parsed:
        print(f"Failed to parse {reference_itp_filepath}. Exiting.")
        exit()

    print("\n--- Starting Atomtype Conversion ---")
    target_data_to_modify = copy.deepcopy(target_data_parsed)

    try:
        modified_target_data, name_map = convert_atom_parameters(target_data_to_modify, reference_data_parsed)
        
        print("\n--- Conversion Summary ---")
        if name_map:
            print("Atomtype name changes:")
            for old, new in name_map.items():
                print(f"  '{old}' -> '{new}'")
        else:
            print("No atomtype names were changed.")

        print("\n--- Head of Modified [ atomtypes ] section (in memory) ---")
        if "atomtypes" in modified_target_data:
            for i, line in enumerate(modified_target_data["atomtypes"]):
                if i < 5: 
                    print(line)
                else:
                    if len(modified_target_data["atomtypes"]) > 5: print("...")
                    break
        else:
            print("[ atomtypes ] section not found.")

        print("\n--- Head of Modified [ atoms ] section (in memory) ---")
        if "atoms" in modified_target_data:
            for i, line in enumerate(modified_target_data["atoms"]):
                if i < 5:
                    print(line)
                else:
                    if len(modified_target_data["atoms"]) > 5: print("...")
                    break
        else:
            print("[ atoms ] section not found.")
            
        write_itp_file(output_itp_filepath, modified_target_data, target_itp_filepath)

    except ValueError as e:
        print(f"Processing Error: {e}")
    except Exception as e:
        print(f"An unexpected error occurred during conversion or writing: {e}")
        import traceback
        traceback.print_exc()