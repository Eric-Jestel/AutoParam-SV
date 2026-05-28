import argparse
import os

def modify_top_file(input_filepath: str, output_filepath: str, molecule_id: str):
    """
    Reads an existing GROMACS .top file, modifies it according to specified rules,
    and writes the result to a new .top file.
    """
    try:
        with open(input_filepath, 'r') as f_in:
            original_lines = f_in.readlines()
    except FileNotFoundError:
        print(f"Error: Input topology file not found at '{input_filepath}'")
        return

    modified_lines = []
    skipping_defaults_content = False 
    processed_itp_include = False
    ff_block_added = False # Flag to ensure ff_block is added only once

    ff_include_block = [
        "\n",
        "; Include Chen-Garcia forcefield\n",
        "#include \"amber99-Chen-Garcia-BB.ff/forcefield.itp\"\n\n"
    ]
    water_ions_include_block = [
        "\n",
        "; Include tip4p water \n",
        "#include \"amber99-Chen-Garcia-BB.ff/tip4pew.itp\"\n",
        "; Include ions \n",
        "#include \"amber99-Chen-Garcia-BB.ff/ions.itp\"\n"
    ]
    
    target_molecule_itp_include_line = f'#include "{molecule_id}_updated_GMX.itp"'
    comment_before_target_include = f'; Include {molecule_id}_updated_GMX.itp topology'

    print(f"DEBUG: Constructed target include line: '{target_molecule_itp_include_line}'")
    print(f"DEBUG: Constructed comment before include: '{comment_before_target_include}'")

    for i, line in enumerate(original_lines):
        stripped_line = line.strip()
        
        if stripped_line: 
            print(f"DEBUG: Line {i+1}: Stripped='{stripped_line}', Original='{line.rstrip()}'")
        else:
            print(f"DEBUG: Line {i+1}: BLANK LINE")

        if stripped_line == "[ defaults ]":
            print(f"DEBUG: Found '[ defaults ]' at line {i+1}. Starting to skip defaults content.")
            skipping_defaults_content = True
            continue

        if skipping_defaults_content:
            # Stop skipping if we hit the comment OR the include line itself
            if stripped_line == comment_before_target_include or stripped_line == target_molecule_itp_include_line:
                print(f"DEBUG: Found sentinel line '{stripped_line}' at line {i+1}. Stopping skip of defaults content.")
                skipping_defaults_content = False
                # This line (comment or include) needs to be processed by the logic below.
            else:
                print(f"DEBUG: Skipping line {i+1} (inside defaults): '{stripped_line}'")
                continue
        
        # --- If we are here, we are NOT skipping the line due to defaults content ---

        # Case 1: Current line is the comment before the target ITP include
        if not ff_block_added and stripped_line == comment_before_target_include:
            print(f"DEBUG: Found comment line '{comment_before_target_include}' at line {i+1}. Adding FF block BEFORE it.")
            modified_lines.extend(ff_include_block)
            modified_lines.append(line) # Add the comment line itself
            ff_block_added = True
        
        # Case 2: Current line is the target ITP include
        elif not processed_itp_include and stripped_line == target_molecule_itp_include_line:
            print(f"DEBUG: MATCH FOUND for ITP include '{target_molecule_itp_include_line}' at line {i+1}!")
            if not ff_block_added:
                # This means the comment line was missing or skipped, and the include line itself stopped the defaults skip.
                print(f"DEBUG: FF block not yet added (comment was missing/skipped). Adding FF block now BEFORE include line.")
                modified_lines.extend(ff_include_block)
                ff_block_added = True # Ensure it's marked as added
            
            modified_lines.append(line) # Add the target ITP include line
            modified_lines.extend(water_ions_include_block)
            processed_itp_include = True
        
        # Case 3: Any other line
        else:
            modified_lines.append(line)


    if not processed_itp_include:
        print(f"Warning: The target molecule include line '{target_molecule_itp_include_line}' was NOT found after processing all lines. Additional includes might not be placed correctly.")
    if not ff_block_added and processed_itp_include: # Should ideally not happen if include was processed
        print(f"Warning: ITP include was processed, but FF block was not added. This indicates an issue if comment was expected.")


    try:
        with open(output_filepath, 'w') as f_out:
            f_out.writelines(modified_lines)
        print(f"Successfully modified topology written to '{output_filepath}'")
    except IOError:
        print(f"Error: Could not write to output file '{output_filepath}'")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Modify a GROMACS .top file by removing [defaults] and adding specific includes.")
    parser.add_argument("molecule_id", 
                        help="The identifier for the molecule (e.g., C3, D4), used to construct file paths.")
    args = parser.parse_args()

    molecule_id = args.molecule_id

    input_top_file = os.path.join(f"{molecule_id}_updated.acpype", f"{molecule_id}_updated_GMX.top")
    output_top_file = f"{molecule_id}_GMX.top" 

    print(f"Processing molecule ID: {molecule_id}")
    print(f"Input .top file: {input_top_file}")
    print(f"Output .top file: {output_top_file}")

    if not os.path.exists(input_top_file):
        print(f"Error: Input .top file not found at '{input_top_file}'.")
        print(f"Make sure you are in the correct directory (e.g., .../{molecule_id}/) and the file exists.")
    else:
        modify_top_file(input_top_file, output_top_file, molecule_id)