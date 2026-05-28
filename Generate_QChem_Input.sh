#!/bin/bash

# Read charge and multiplicity (format: "<charge> <multiplicity>")
CHARGE_MULT=$(cat "${1}_charge_mult.txt")
charge=$(echo "${CHARGE_MULT}" | awk '{print $1}')
mult=$(echo "${CHARGE_MULT}" | awk '{print $2}')

# Determine whether to use unrestricted calculations
if [ -n "$mult" ] && [ "$mult" -gt 1 ]; then
	UNRESTRICTED=TRUE
else
	UNRESTRICTED=FALSE
fi

cat <<EOF > QChem_input_${1}
\$molecule
${CHARGE_MULT}
EOF

# Append the z-matrix from the .gzmat file while being robust to
# varying header lengths. Skip comment lines and the original charge/multiplicity
# line from the gzmat so we control the header above. Preserve the Variables
# section (and its assignments) so Q-Chem receives the z-matrix correctly.
awk -v cm="${CHARGE_MULT}" '
	/^[!#]/ { next }        # skip comment lines
	NF==0 { next }         # skip empty lines
	$0==cm { next }        # skip the charge/multiplicity line in the gzmat
	{ print }
' "${1}.gzmat" >> "QChem_input_${1}"

cat <<EOF >> QChem_input_${1}
$end

$rem
JOBTYPE OPT
METHOD HF
UNRESTRICTED ${UNRESTRICTED}
# Use a valid Pople basis string (was malformed: 6-31G+G* -> 6-31+G*)
BASIS 6-31+G*
SCF_MAX_CYCLES 300
GEOM_OPT_MAX_CYCLES 120
SCF_GUESS SAP
SCF_ALGORITHM ADIIS_DIIS
THRESH 12
$end


$molecule
read
$end

$rem
JOBTYPE OPT
METHOD HF
UNRESTRICTED ${UNRESTRICTED}
BASIS cc-pVDZ
GEOM_OPT_MAX_CYCLES 400
$end


$molecule
read
$end

$rem
JOBTYPE SP
METHOD HF
UNRESTRICTED ${UNRESTRICTED}
SYM_IGNORE TRUE
# Match the first job's basis for single-point RESP calculation
BASIS 6-31+G*
RESP_CHARGES TRUE
$end

EOF


