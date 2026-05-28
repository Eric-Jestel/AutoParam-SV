import os
import argparse

def open_file_and_read_lines(filename):
    """
    Finds a file with the given name, opens it, and returns its content
    as a list of strings, with each string representing a line.
    """
    try:
        with open(filename, 'r') as f:
            lines = f.readlines()
        # Remove newline characters and leading/trailing spaces from each line
            return [line.strip() for line in lines]
    except FileNotFoundError:
        print(f"Error: File '{filename}' not found.")
        return []
    except Exception as e:
        print(f"An error occurred: {e}")
        return []

def extract_nuclear_orientation(lines):
    """
    Extracts the standard nuclear orientation data and Merz-Kollman charges
    from a list of strings (typically from a Gaussian output file).

    Args:
        lines: A list of strings from the input file.

    Returns:
        A list of lists, where each inner list contains 6 elements:
        [AtomNumber, AtomSymbol, X_coord, Y_coord, Z_coord, Charge].
        Returns an empty list if essential data (like orientation) is not found
        or if blocks are malformed.
    """
    
    orientation_data = []
    charges_map = {} # Store charges keyed by atom serial number (as string)

    # --- Extract Nuclear Orientation ---
    orient_start_header_line1 = "----------------------------------------------------------------"
    orient_start_header_line2 = "Standard Nuclear Orientation (Angstroms)"
    orient_start_header_line4 = " ----------------------------------------------------------------"
    orient_end_marker = "----------------------------------------------------------------"
    orient_start_index = -1

    # Find the start of the orientation block
    for i in range(len(lines) - 3): # Need at least 4 lines for the header
        if (lines[i].strip() == orient_start_header_line1.strip() and
            lines[i+1].strip() == orient_start_header_line2.strip() and
            lines[i+3].strip() == orient_start_header_line4.strip()):
            orient_start_index = i + 4 # Data starts after the full header
            break
    
    if orient_start_index == -1:
        print("Warning: Standard Nuclear Orientation block not found.")
    else:
        # Extract lines until the end marker
        for i in range(orient_start_index, len(lines)):
            line = lines[i].strip()
            if line == orient_end_marker.strip():
                break
            if line: # Ensure the line is not empty
                columns = line.split()
                # Expecting 5 columns for orientation based on original parsing:
                # AtomNum, AtomSymbol (or Type), X, Y, Z
                # Example: "1 C 1.234 2.345 3.456" (after some processing)
                # Gaussian output is typically: AtomNum, AtomicNum, AtomicType, X, Y, Z (6 columns)
                # For consistency with how replacePDB uses it (X,Y,Z at index 2,3,4 of a 5-element list),
                # we'll stick to 5 columns for the orientation part if that's the established internal format.
                # If the input is truly 6 columns from Gaussian, this part might need adjustment
                # or the original code was simplifying it. Assuming 5 columns as per implied usage.
                if len(columns) == 5: 
                    orientation_data.append(columns)
                # else:
                    # print(f"Warning: Orientation line '{line}' does not have 5 columns as expected by current parsing logic.")
    
    if not orientation_data:
        print("Error: No nuclear orientation data was extracted. Cannot proceed with charge matching.")
        return []

    # --- Extract Charges ---
    charge_header_keyword1 = "Merz-Kollman RESP Net Atomic Charges"

    charge_data_start_index = -1
    # Find charge block header
    # Header structure:
    # Line i:    Contains "Merz-Kollman RESP Net Atomic Charges"
    # Line i+1:  Blank or other content
    # Line i+2:  Contains "Atom                 Charge (a.u.)"
    # Line i+3:  Is "----------------------------------------"
    # Line i+4:  Data starts
    for i in range(len(lines) - 3): 
        line_i_stripped = lines[i].strip()

        if charge_header_keyword1 in line_i_stripped: # Check if it's the separator
            charge_data_start_index = i + 4 # Data starts after the separator line
            break
            
    if charge_data_start_index != -1:
        for i in range(charge_data_start_index, len(lines)):
            line = lines[i].strip()
            # End conditions for charge block: another separator line, or an empty line
            if line.startswith("----") or not line:
                break
            
            parts = line.split()
            # Expecting: AtomSerialNo AtomSymbol ChargeValue (3 parts)
            # E.g., "1 C -0.12345"
            if len(parts) == 3: 
                try:
                    atom_serial = parts[0] # This is the key for matching
                    charge_value = parts[2]
                    charges_map[atom_serial] = charge_value
                except IndexError: 
                    print(f"Warning: Error parsing charge line (IndexError): '{line}'")
            elif len(parts) > 0 : 
                print(f"Warning: Charge line format unexpected (expected 3 parts, got {len(parts)}): '{line}'")
    else:
        print("Warning: Merz-Kollman RESP Net Atomic Charges block not found. Charges will be 'N/A'.")

    # --- Combine Data ---
    combined_data = []
    for orient_row in orientation_data:
        # orient_row is expected to be [AtomNum, AtomSymbol, X, Y, Z] (5 elements)
        if len(orient_row) < 1: # Should not happen
            continue
        atom_serial_orient = orient_row[0] 
        charge = charges_map.get(atom_serial_orient, "N/A") # Default if charge not found
        if charge == "N/A" and charges_map: # Only warn if charges were expected but not found for this atom
            print(f"Warning: No charge found for atom serial {atom_serial_orient}. Using 'N/A'.")
        combined_data.append(orient_row + [charge]) # Appends charge as the 6th item
        
    if not combined_data and orientation_data:
        print("Warning: Data combination resulted in empty list, though orientation data was found.")
    
    return combined_data

def replacePDB(pdbName, lines):
    """
    Given a file name and a list of atom data, identifies ATOM/HETATM records in the PDB file,
    then substitutes in the coordinates from the 'lines' argument,
    then writes a new file, "$pdbName_updated.pdb".
    
    Args:
        pdbName: The name of the PDB file to be modified.
        lines: A list of lists of strings. Each inner list represents an atom and is
               expected to contain atom information, with coordinate values (x, y, z)
               as strings at indices 2, 3, and 4 respectively.
               For example, an inner list might be ["1", "C", "1.234", "2.345", "3.456", ...].
    
    Returns:
        Nothing
    """
    
    #Opens PDB file as a subset of strings. Reads from line 3 to a line that starts with "CONECT", which is the end of the coordinate section. Trims whitespace and newlines. Splits each line into columns
    #Identifies the coordinates in the PDB file. Columns 5-7 (0 indexed) are the x, y, z coordinates
    #Replaces each one with the corresponding coordinate in lines. Items 2-4 (0 indexed) are the x, y, z coordinates. Each must be trimmed or appended to EXACTLY 3 decimal places
    #Writes a new file with the updated coordinates and all other data from the original, potentially requiring another read of the original
    #Spacings are kept consistent and are listed here:
    '''
        Columns	Data 	Justification	Data Type
1-6	“HETATM”		character
7-11#	Atom serial number	right	integer
13-16	Atom name	left*	character
17	Alternate location indicator		character
18-20§	Residue name	right	character
22	Chain identifier		character
23-26	Residue sequence number	right	integer
27	Code for insertions of residues		character
31-38	X orthogonal Å coordinate	right	real (8.3)
39-46	Y orthogonal Å coordinate	right	real (8.3)
47-54	Z orthogonal Å coordinate	right	real (8.3)
55-60	Occupancy	right	real (6.2)
61-66	Temperature factor	right	real (6.2)
73-76	Segment identifier¶	left	character
77-78	Element symbol	right	character
79-80	Charge		character
    '''
    import os

    original_pdb_file_lines: list[str] = []
    try:
        with open(pdbName, 'r') as f_in:
            original_pdb_file_lines = f_in.readlines()
    except FileNotFoundError:
        print(f"Error: PDB file '{pdbName}' not found.")
        return
    except Exception as e:
        print(f"An error occurred while reading '{pdbName}': {e}")
        return

    updated_pdb_lines: list[str] = []
    new_coord_idx = 0

    for line_num, pdb_line_raw in enumerate(original_pdb_file_lines):
        pdb_line_stripped = pdb_line_raw.rstrip('\n')

        if pdb_line_stripped.startswith("ATOM  ") or pdb_line_stripped.startswith("HETATM"):
            if new_coord_idx < len(lines):
                parts = lines[new_coord_idx]

                if len(parts) < 5: # Expecting at least 5 parts if coords are at index 2,3,4 e.g. "Num Symbol X Y Z"
                    print(f"Warning: New coordinate line (index {new_coord_idx}) '{parts}' is malformed. Using original PDB coordinates for this atom.")
                    updated_pdb_lines.append(pdb_line_raw)
                    new_coord_idx += 1 # Advance to next new coordinate line for next PDB atom
                    continue
                
                try:
                    # As per docstring: "Items 2-4 (0 indexed) are the x, y, z coordinates" after splitting.
                    x_val = float(parts[2])
                    y_val = float(parts[3])
                    z_val = float(parts[4])
                except (ValueError, IndexError):
                    print(f"Warning: Could not parse X,Y,Z from new coordinate line (index {new_coord_idx}) '{parts}'. Using original PDB coordinates for this atom.")
                    updated_pdb_lines.append(pdb_line_raw)
                    new_coord_idx += 1
                    continue

                # Format coordinates to PDB specification: 8 characters wide, 3 decimal places, right-justified.
                x_coord_fmt = f"{x_val:8.3f}"
                y_coord_fmt = f"{y_val:8.3f}"
                z_coord_fmt = f"{z_val:8.3f}"

                # PDB format is strict. Ensure formatted strings are exactly 8 characters.
                # Python's f-string :8.3f should handle this, but numbers too large (e.g., 10000.0) 
                # might produce strings longer than 8 chars (e.g., "10000.000" is 9 chars).
                if len(x_coord_fmt) > 8 or len(y_coord_fmt) > 8 or len(z_coord_fmt) > 8:
                    print(f"Warning: New coordinate values for atom {new_coord_idx + 1} ({x_val}, {y_val}, {z_val}) are too large to fit PDB format (8.3f). Using original PDB coordinates.")
                    updated_pdb_lines.append(pdb_line_raw)
                    new_coord_idx += 1
                    continue
                
                # Ensure the PDB line is long enough to be sliced.
                if len(pdb_line_stripped) < 54:
                    print(f"Warning: PDB ATOM/HETATM line {line_num + 1} is too short ('{pdb_line_stripped}'). Using original PDB coordinates.")
                    updated_pdb_lines.append(pdb_line_raw)
                    new_coord_idx += 1
                    continue

                # Reconstruct the PDB line:
                # Prefix: characters 1-30
                # X-coordinate: characters 31-38
                # Y-coordinate: characters 39-46
                # Z-coordinate: characters 47-54
                # Suffix: characters 55 onwards
                prefix = pdb_line_stripped[0:30]
                suffix = pdb_line_stripped[54:]
                
                updated_line = f"{prefix}{x_coord_fmt}{y_coord_fmt}{z_coord_fmt}{suffix}\n"
                updated_pdb_lines.append(updated_line)
                new_coord_idx += 1
            else:
                # No more new coordinate data, but more ATOM/HETATM lines in PDB file.
                print(f"Warning: Ran out of new coordinate data. Original coordinates kept for PDB atom at line {line_num + 1}.")
                updated_pdb_lines.append(pdb_line_raw)
        else:
            # Not an ATOM or HETATM line, keep it as is.
            updated_pdb_lines.append(pdb_line_raw)

    if new_coord_idx < len(lines):
        print(f"Warning: {len(lines) - new_coord_idx} new coordinate entries were not used as PDB file had fewer ATOM/HETATM records or due to previous skips.")

    base, ext = os.path.splitext(pdbName)
    output_filename = f"{base}_updated{ext}"
    if not ext: # If original pdbName had no extension, default to .pdb
        output_filename = f"{base}_updated.pdb"

    try:
        with open(output_filename, 'w') as f_out:
            f_out.writelines(updated_pdb_lines)
        print(f"Successfully wrote updated PDB file to '{output_filename}'")
    except Exception as e:
        print(f"An error occurred while writing '{output_filename}': {e}")

def write_charges_data_file(base_pdb_name, data_with_charges):
    """
    Writes the combined atom data (including charges) to a text file.
    The output filename will be derived from base_pdb_name, ending with "_charges.txt".

    Args:
        base_pdb_name: The base name for the output file (e.g., "A1.pdb" or "A1").
        data_with_charges: A list of lists, where each inner list contains 6 items:
                           [AtomNum, AtomSymbol, X, Y, Z, Charge].
    """

    if not data_with_charges:
        print("No data to write to charges file.")
        return

    base, _ = os.path.splitext(base_pdb_name) 
    output_filename = f"{base}_charges.txt"

    try:
        with open(output_filename, 'w') as f_out:
            # Write a header for the charges.txt file
            f_out.write(f"{'AtomN':>7} {'Symbol':>7} {'X':>10} {'Y':>10} {'Z':>10} {'Charge':>10}\n")
            f_out.write("-" * 60 + "\n") # Separator line
            for row in data_with_charges:
                if len(row) == 6:
                    # Format each item in the row for alignment
                    atom_n_str = str(row[0])
                    symbol_str = str(row[1])
                    x_str = str(row[2])
                    y_str = str(row[3])
                    z_str = str(row[4])
                    charge_str = str(row[5])
                    f_out.write(f"{atom_n_str:>7} {symbol_str:>7} {x_str:>10} {y_str:>10} {z_str:>10} {charge_str:>10}\n")
                else:
                    print(f"Warning: Skipping malformed row in data_with_charges: {row}")
        print(f"Successfully wrote combined data to '{output_filename}'")
    except Exception as e:
        print(f"An error occurred while writing '{output_filename}': {e}")

def main():


    """
    Main function to execute the script.
    """
    parser = argparse.ArgumentParser(description="Process Gaussian output and update PDB files.")
    parser.add_argument("gaussian_output_filename", help="Path to the Gaussian output file containing orientation and charges.")
    parser.add_argument("pdb_filename_to_update", help="Path to the PDB file to be updated.")
    
    args = parser.parse_args()
    gaussian_output_filename = args.gaussian_output_filename
    pdb_filename_to_update = args.pdb_filename_to_update


    # Read the Gaussian output file
    all_lines_from_gaussian_output = open_file_and_read_lines(gaussian_output_filename)
    
    if not all_lines_from_gaussian_output:
        print(f"Could not read '{gaussian_output_filename}'. Exiting.")
        return

    # Extract orientation (AtomNum, Symbol, X, Y, Z) and charges.
    # Each row in extracted_data will have 6 items: [AtomNum, Symbol, X, Y, Z, Charge]
    extracted_data = extract_nuclear_orientation(all_lines_from_gaussian_output)

    if extracted_data:
        print(f"\nExtracted Orientation and Charge Data (first 5 rows from '{gaussian_output_filename}'):")
        for row in extracted_data[:5]: # Print a sample
            print(row)
        print("...\n")
        
        # Update PDB file with new coordinates.
        # replacePDB uses indices 2, 3, and 4 from each inner list for X, Y, Z coordinates.
        # The 6th item (charge) will be ignored by replacePDB.
        replacePDB(pdb_filename_to_update, extracted_data)

        # Write the combined data (AtomNum, Symbol, X, Y, Z, Charge) to a new text file.
        # The output filename will be based on the PDB filename (e.g., "A1_charges.txt").
        write_charges_data_file(pdb_filename_to_update, extracted_data)
    else:
        print(f"No valid orientation and/or charge data found in '{gaussian_output_filename}'. No files updated or created.")


main()