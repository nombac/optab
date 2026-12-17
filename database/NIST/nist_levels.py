"""Read NIST CSV, recording explicitly excluded unusable levels."""
import csv
import json
import math
import re
import sys
from pathlib import Path


# ASD ions observed with only a zero-energy configuration and no ground g.
# A future record with a valid weight is processed normally.
MISSING_GROUND = {
    59: range(6, 9), 60: range(5, 11), 61: range(5, 12), 62: range(6, 13),
    63: range(5, 14), 64: (*range(5, 13), 14), 65: range(5, 14),
    66: range(5, 15), 67: range(5, 16), 68: range(5, 15),
    69: (6, 7, 8, 9, 11, 12, 13), 70: (5, 7, 8, 9, 12, 13),
    71: (6, 7, 9, 10, 13, 14), 72: (6, 7, 8, 10, 11, 15),
    73: (7, 8, 9, 11, 16), 75: (17,),
    **{z: (z-59, z-58) for z in range(76, 80)},
    **{z: (z-60, z-58) for z in range(80, 84)},
    **{z: (z-58,) for z in range(84, 93)},
}


def unwrap(cell):
    return cell[2:-1] if cell.startswith('="') and cell.endswith('"') else cell


def advised_weight(atomic_number, ion_charge, conf, term, weight):
    # Explicit scope of the ASD expert advice supplied by the user.
    orbitals = 'spdfghiklmnoqrtu'
    neon = {'1s2.10[k-m]', '1s2.11[k-n]', '1s2.12[k-o]',
            '1s2.13[g-q]', '1s2.14[f-r]', '1s2.15[g-t]', '1s2.16[h-u]'}
    magnesium = {'3s.6h', '3s.7h', '3s.7i', '3s.8h',
                 '3s.9h', '3s.9i', '3s.9k'}
    if (atomic_number, ion_charge) == (10, 7) and conf in neon and term == '' and weight == '0':
        lo, hi = conf[-4], conf[-2]
        return sum(2 * (2*l + 1) for l in range(orbitals.index(lo), orbitals.index(hi)+1))
    if (atomic_number, ion_charge) == (12, 0) and conf in magnesium and weight == '':
        l = orbitals.index(conf[-1])
        if term == conf[-1].upper() + ('*' if l % 2 else ''):
            return 4 * (2*l + 1)
    return None


def read_csv(csv_path, atomic_number, ion_charge=None):
    path = Path(csv_path)
    states, limits, excluded, fatal, model_omissions = [], [], [], [], []
    first_level = True
    omit = False
    supplemented = []
    with path.open(newline='') as stream:
        # Be III ASD export has unescaped quotes around the 2,3.sp+/- labels.
        if (atomic_number, ion_charge) == (4, 2):
            stream = (re.sub(r'^"="""(2,3[.]sp[+-])"""",', r'"=""""\1""""",', line)
                      for line in stream)
        reader = csv.reader(stream, strict=True)
        header = next(reader, None)
        expected = ['Configuration', 'Term', 'g', 'Prefix', 'Level (cm-1)', 'Suffix']
        if header != expected:
            raise ValueError(f'{path}: unexpected CSV header: {header!r}')
        for line, row in enumerate(reader, 2):
            if not row:
                continue
            if len(row) == 7 and row[-1] == '':
                row = row[:-1]
            if len(row) != 6:
                fatal.append(f'line {line}: expected six fields, got {len(row)}')
                continue
            conf, term, weight, prefix, energy, suffix = map(unwrap, row)
            numeric = re.fullmatch(r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?', energy)
            value = float(energy) if numeric else None
            energy_ok = value is not None and math.isfinite(value) and value >= 0
            if term == 'Limit':
                if not energy_ok or value <= 0:
                    fatal.append(f'line {line}: invalid ionization limit {energy!r}')
                limits.append(energy)
                continue
            replacement = advised_weight(atomic_number, ion_charge, conf, term, weight)
            if replacement is not None and energy_ok:
                record = dict(line=line, configuration=conf, term=term,
                              original_g=weight, adopted_g=replacement, energy=energy,
                              reason='ASD expert advice: sum 2(2l+1) for Ne VIII; 4(2l+1) for Mg I')
                supplemented.append(record)
                print(f'SUPPLEMENTED {path.name}: ' + json.dumps(record), flush=True)
                weight = str(replacement)
            reason = []
            if not energy_ok:
                reason.append('missing, nonfinite, or negative energy')
            if not weight.isdigit() or int(weight) <= 0:
                reason.append('missing or non-positive statistical weight')
            if len(term) > 32 or len(conf) > 64:
                fatal.append(f'line {line}: term/configuration exceeds HDF5 field width')
            if (first_level and ion_charge in MISSING_GROUND.get(atomic_number, ())
                    and value == 0 and weight == '' and term in ('', '*') and '4f' in conf):
                first_level = False
                omit = True
                excluded.append(dict(line=line, configuration=conf, term=term, g=weight,
                                     energy=energy, reason='missing ground statistical weight'))
                continue
            if first_level and (not energy_ok or value != 0 or reason):
                fatal.append(f'line {line}: unusable ground state')
            first_level = False
            if reason:
                record = dict(line=line, configuration=conf, term=term, g=weight,
                              energy=energy, reason='; '.join(reason))
                excluded.append(record)
                print(f'EXCLUDED {path.name}: ' + json.dumps(record, ensure_ascii=False), flush=True)
                if value == 0:
                    fatal.append(f'line {line}: unusable zero-energy level')
                continue
            # Preserve the existing hydrogen n-shell model, without double counting.
            if atomic_number == 1 and not (conf == '1s' or conf.isdigit()):
                model_omissions.append(line)
                continue
            quote = lambda s: '"' + s.replace('"', '""') + '"'
            states.append((value, f'{weight} {energy} {quote(term)} {quote(conf)}\n'))
    if not limits:
        fatal.append('missing ionization limit')
    if omit and (states or len(excluded) != 1 or len(limits) != 1):
        fatal.append('expected only the ground configuration and one ionization limit')
    if not omit and (not states or states[0][0] != 0):
        fatal.append('missing usable ground state at zero energy')
    report = dict(source=str(path), accepted=len(states), excluded=excluded, supplemented=supplemented,
                  hydrogen_model_omitted_lines=model_omissions, fatal_errors=fatal, ionization_limits_cm1=limits)
    path.with_suffix(path.suffix + '.validation.json').write_text(json.dumps(report, indent=2)+'\n')
    print(f'{path.name}: accepted={len(states)}, excluded={len(excluded)}, '
          f'model_omissions={len(model_omissions)}, fatal_errors={len(fatal)}', flush=True)
    if fatal:
        raise ValueError(f'{path}:\n'+'\n'.join(fatal))
    if omit:
        print(f'WARNING: {path.name}: missing ground g, omitting levels and retaining ionization limit',
              file=sys.stderr)
        return '# OMIT missing ground g\n', limits[0] + '\n'
    return ''.join(s for _, s in states), min(limits, key=float)+'\n'


def convert_csv(csv_path, states_path, ionize_path, atomic_number, ion_charge=None):
    states, limit = read_csv(csv_path, atomic_number, ion_charge)
    Path(states_path).write_text(states)
    Path(ionize_path).write_text(limit)
