#!/bin/bash

CHARGE_MULT=$(cat "${1}_charge_mult.txt")

cat <<EOF > QChem_input_${1}
\$molecule
${CHARGE_MULT}
EOF

tail -n +7 "${1}.gzmat" | grep -v "Variables" >> "QChem_input_${1}"

cat <<'EOF' >> QChem_input_${1}
$end

$rem
JOBTYPE OPT
METHOD HF
UNRESTRICTED FALSE
BASIS 6-31G+G*
$end

@@@

$molecule
read
$end

$rem
JOBTYPE OPT
METHOD HF
UNRESTRICTED FALSE
BASIS cc-pVDZ
$end


@@@

$molecule
read
$end

$rem
JOBTYPE SP
METHOD HF
UNRESTRICTED TRUE
SYM_IGNORE TRUE
BASIS 6-31G*
RESP_CHARGES TRUE
$end

EOF


