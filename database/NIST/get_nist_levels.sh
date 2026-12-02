#!/bin/bash
set -euo pipefail
#
# Retrieve energy levels and ionization energy from NIST Atomic Spectra Database
#

dir=levels
echo ${dir}

atom_min=1
atom_max=92
#atom_min=69
#atom_max=69
for atom in `seq ${atom_min} ${atom_max}` ; do
    charge_min=0
    charge_max=`expr ${atom} - 1`
#    charge_min=14
#    charge_max=14
    for charge in `seq ${charge_min} ${charge_max}` ; do
	name=nist_`printf %03d ${atom}`.`printf %02d ${charge}`
	file_tmp=${dir}/${name}.tmp
	file_states=${dir}/${name}.states
	file_ionize=${dir}/${name}.ionize

	URL="https://physics.nist.gov/cgi-bin/ASD/energy1.pl?encodedlist=XXT2&de=0&spectrum=Z%3D${atom}+${charge}&submit=Retrieve+Data&units=0&format=2&output=0&page_size=15&multiplet_ordered=1&conf_out=on&term_out=on&level_out=on&g_out=on&temp="

	wget -q -O ${file_tmp} ${URL}
	echo ${name}

        python3 - "${file_tmp}" "${file_states}" "${file_ionize}" "${atom}" "${charge}" <<'PYTHON'
import sys
from nist_levels import convert_csv
convert_csv(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
PYTHON

        # Retain the source CSV for reproducibility.
    done
done

touch ${dir}/levels_status.dat
