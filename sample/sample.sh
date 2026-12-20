#!/bin/bash
set -euo pipefail

cd "$(dirname "$0")"
root=$(cd .. && pwd)
fc="$root/eos/FastChem"
for path in src/a.out eos/src/prep_FastChem eos/src/convert_FastChem eos/FastChem/fastchem; do
    test -x "$root/$path" || { echo "Missing executable: $path" >&2; exit 1; }
done
for item in h5/NIST.h5 h5/gfgam.h5 h5/CHIANTI_APAP.h5 H2plus/h2plus.dat \
            1016620_Supplementary_Data/gauntff.dat Karzas_Latter_1961.tsv photo/{photo,table1}.dat; do
    test -s "$root/database/$item" || { echo "Missing database/$item" >&2; exit 1; }
done

# Keep the preprocessor's relative paths inside a new run directory.
mkdir run
mkdir -p run/{input,output,eos/src,eos/FastChem/input}
cp input/{fort.5,species_id.dat} run/input/
cp "$root/eos/src/"{prep_FastChem.dat,electron_affinity.tsv} run/eos/src/
cp "$fc/input/"{element_abundances_solar.dat,logK_ext.dat} run/eos/FastChem/input/
ln -s "$root/database" run/database
cd run
(cd eos/src && "$root/eos/src/prep_FastChem")
(
    cd eos/FastChem
    # Tighten the chemistry tolerance for the reference grid.
    sed 's/^ 1[.]0e-4$/ 1.0e-11/' input/config.input_sample > input/config.reference
    test "$(grep -Fxc ' 1.0e-11' input/config.reference)" -eq 2
    "$fc/fastchem" input/config.reference
    python3 - <<'PY'
from pathlib import Path
import numpy as np

rows = Path("output/sample_monitor.dat").read_text().splitlines()[1:]
if len(rows) != 861:
    raise SystemExit(f"Expected 861 FastChem rows, found {len(rows)}")
for i, row in enumerate(rows, 1):
    fields = row.split()
    if len(fields) != 39 or fields[4:6] != ["ok", "ok"] or set(fields[11:]) != {"ok"}:
        raise SystemExit(f"FastChem monitor failed at layer {i}: {row}")
data = np.loadtxt("output/sample.dat")
if not np.isfinite(data).all() or (data < 0).any():
    raise SystemExit("Invalid FastChem number-density output")
grid = np.column_stack((np.tile(np.logspace(-10, 0, 21), 41),
                        np.repeat(np.logspace(2.5, 7.5, 41), 21)))
np.testing.assert_allclose(data[:, :2], grid, rtol=1e-12, atol=0)
PY
)
(
    cd input
    cp "$fc/list_id_FastChem.txt" .
    "$root/eos/src/convert_FastChem" ../eos/FastChem/output/sample.dat HCN \
        ../eos/FastChem/input/thermo_sample.dat "$fc/fastchem_src/chem_input/chemical_elements.dat"
    mv sample.h5 eos.h5
)
for item in h5 1016620_Supplementary_Data Karzas_Latter_1961.tsv photo; do
    ln -s "../database/$item" input/
done

ranks=$(awk '/^[klmj]prc =/ {n++; p=(n==1 ? $3 : p*$3)} END {if(n!=4 || p<1) exit 1; print p}' input/fort.5)
mpirun --oversubscribe --bind-to none -np "$ranks" "$root/src/a.out"
python3 ../python/plot_sample.py
