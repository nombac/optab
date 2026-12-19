#!/bin/bash
set -euo pipefail

cd "$(dirname "$0")"
root=$(cd .. && pwd)
mkdir run
mkdir run/input run/output
cp sample/input/{fort.5,species_id.dat} run/input/
table="$root/work/FastChem-lnk_interpolate_dev/output/sample.dat"
(
    cd run/input
    cp "$root/eos/FastChem/list_id_FastChem.txt" .
    "$root/eos/src/convert_FastChem" "$table" HCN
    mv sample.h5 eos.h5
)
for item in h5 1016620_Supplementary_Data Karzas_Latter_1961.tsv photo; do
    test -e "$root/database/$item" || { echo "Missing database/$item" >&2; exit 1; }
    ln -s "$root/database/$item" run/input/
done

cd run
ranks=$(awk '/^[klmj]prc =/ {n++; p=(n==1 ? $3 : p*$3)} END {if(n!=4 || p<1) exit 1; print p}' input/fort.5)
mpirun --oversubscribe --bind-to none -np "$ranks" "$root/src/a.out"
python3 ../python/plot_sample.py
