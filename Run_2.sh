#!/bin/bash

if [ -z "$1" ] || [ -z "$2" ]; then
    echo "Usage: $0 <dir_list_file> <drug_name_list_file>"
    exit 1
fi

if [ ! -f "$1" ]; then
    echo "Error: Directory list file '$1' not found."
    exit 1
fi

if [ ! -f "$2" ]; then
    echo "Error: Drug name list file '$2' not found."
    exit 1
fi

# Read directory names into an array
mapfile -t dir_array < "$1"
# Read drug names into an array
mapfile -t drug_name_array < "$2"

# Check if the number of items in both files match
if [ ${#dir_array[@]} -ne ${#drug_name_array[@]} ]; then
    echo "Error: The number of lines in '$1' (${#dir_array[@]}) and '$2' (${#drug_name_array[@]}) do not match."
    exit 1
fi

# Iterate over the indices of the dir_array
for idx in "${!dir_array[@]}"; do
    i="${dir_array[$idx]}"
    current_drug_name="${drug_name_array[$idx]}"

    cd "$i"
    if [ $? -ne 0 ]; then
        echo "Error: Failed to cd into directory '$i'. Skipping."
        continue
    fi

    echo "Processing directory: $i with drug name: $current_drug_name"

    python3 ../Parse_QChem_Output.py "QChem_output_$i" "$i.pdb"

    obabel -i pdb "${i}_updated.pdb" -o mol2 -O "${i}.mol2"

    python3 ../Mol2_update.py "$i" "$current_drug_name"

    charge=$(awk '{print $1}' ${i}_charge_mult.txt)

    # Use the extracted charge instead of hardcoded 0
    python3 ../acpype_amber18.py -i ${i}_updated.mol2 -n ${charge} -c user
    
    python3 ../Setup_itp.py "${i}"

    python3 ../Setup_top.py "${i}"

    mkdir sim

    cd sim 

    mv ../${i}_GMX.top ./
    mv ../${i}_GMX.itp ./
    mv ../${i}_updated.acpype/${i}_updated_GMX.gro ./${i}_GMX.gro

    cp ../../ions.ff ./ -r

    ls

    cd ../

    cd ../
    if [ $? -ne 0 ]; then
        echo "Error: Failed to cd back from directory '$i'."
        # Depending on desired behavior, you might want to exit or try to continue
    fi

done < "$1" # This < "$1" is now redundant as we use mapfile, but harmless. Can be removed.

echo "Processing complete."
