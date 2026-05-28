#!/bin/bash

echo "Reading SMILES strings"

# Read SMILES strings into an array, one string per line
mapfile -t smiles_array < ${2}

echo "Reading folder names"

# Read folder names (IDs) into an array, one ID per line
mapfile -t folder_names_array < ${1}

# Check if the number of SMILES strings and folder names match
if [ ${#smiles_array[@]} -ne ${#folder_names_array[@]} ]; then
    echo "Error: The number of lines in SMI_strings.txt and FolderNames.txt do not match."
    exit 1
fi

# Iterate over the indices of the folder_names_array
for i in "${!folder_names_array[@]}"; do
    current_id="${folder_names_array[$i]}"
    current_smi_string="${smiles_array[$i]}"

    echo "Processing folder ${current_id}"

    # Create directory named as the ID
    rm "$current_id" -r
    mkdir "$current_id"
    if [ $? -ne 0 ]; then
        echo "Error: Failed to create directory '$current_id'. It might already exist or there's a permission issue."
        continue 
    fi

    cd "$current_id"
    echo "Setting up .smi file"

    # Create ID.smi file containing the corresponding SMILES string
    echo "$current_smi_string" > "$current_id.smi"

    echo "Calculating charge and multiplicity"

    python3 ../Calc_charge_mult.py "$current_id" "$current_smi_string"

    echo "Calling obabel to convert to pdb"

    obabel -i smi "$current_id.smi" -o gzmat -O "$current_id.gzmat" --gen3d

    echo "Creating QChem input file"

	../Generate_QChem_Input.sh "$current_id"

    cd - # Go back to the parent directory
done

echo "Directory setup and PDB generation complete."
