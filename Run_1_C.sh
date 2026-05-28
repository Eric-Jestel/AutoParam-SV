#!/bin/bash



if [ -z "$1" ]; then
	echo "Usage: $0 <filename>"
	exit 1
fi

if [ ! -f "$1" ]; then
	echo "Error: File '$1' not found."
	exit 1
fi

while IFS= read -r i || [[ -n "$i" ]]; do
	echo $i

	sbatch -p minerva -t 7-0 -n 1 -c 256 --mem=0 --exclude=minerva-[01-04] --job-name=$i/QChem_input_$i go.sh $i/QChem_input_$i $i/QChem_output_$i 256


done < "$1"
