"""Build the legacy optab TOPbase dataset in a new, isolated directory."""
from collections import Counter, defaultdict
from pathlib import Path
import math
import subprocess
import tempfile

from bs4 import BeautifulSoup
import requests

HERE = Path(__file__).resolve().parent
BASE = 'https://tiptopbase.obspm.fr'
LIST = '/topbase/list_content?z_min=1&z_max=26&e_min=1&e_max=26'
LEVELS = ('/topbase/get_states?x_sections=False&all_z=on&all_e=on&all_s=on'
          '&all_l=on&all_p=on&all_engy=on&with_engy_wrt_groundstate=on'
          '&with_stat_weight=on&with_engy_wrt_ionization=on')
# Explicit legacy coverage. No failed request is interpreted as an absent ion.
LEVEL_ONLY = {'20.15', '26.13', '26.14', '26.15', '26.16', '26.18',
              '26.21', '26.22', '26.23'}
IONS = {f'{z:02}.{ne:02}' for z in [*range(1, 15), 16, 18, 20, 26]
        for ne in range(1, z+1)} - {'26.25', '26.26'}


def catalog(html):
    result = {}
    for row in BeautifulSoup(html, 'html.parser').select('tbody tr'):
        cells = row.select('td')
        z, ne = int(cells[1].text), int(cells[3].text)
        key = f'{z:02}.{ne:02}'
        link = cells[6].a['href']
        if key in result or not link.startswith('/topbase/get_states?'):
            raise ValueError(f'Unexpected catalog entry for {key}')
        result[key] = int(cells[5].text), int(cells[6].text), link
    if set(result) != IONS:
        raise ValueError(f'Catalog differs from legacy ions: {set(result) ^ IONS}')
    return result


def records(text, header):
    lines = text.splitlines()
    if lines[3].split() != header.split():
        raise ValueError(f'Unexpected TOPbase header: {lines[:4]}')
    return (line.split() for line in lines[5:] if line.strip())


def level(fields):
    z, ne, slp, conf, te, binding, g = fields
    item = (int(z), int(ne), int(slp), conf, float(te), float(binding), int(g))
    if not all(map(math.isfinite, item[4:])) or item[4] < 0 or item[6] <= 0:
        raise ValueError(f'Invalid level: {fields}')
    return item


def read_levels(text, ions):
    groups = defaultdict(list)
    for row in records(text, 'i NZ NE SLP Conf TE(RYD) E(RYD) gi'):
        item = level(row[1:])
        groups[f'{item[0]:02}.{item[1]:02}'].append(item)
    if set(groups) != set(ions):
        raise ValueError('Incomplete or unexpected set of ions')
    for key, rows in groups.items():
        if len(rows) != ions[key][0] or min(r[4] for r in rows) != 0:
            raise ValueError(f'{key}: wrong level count or missing ground state')
        # More tightly bound states first. Resolve ties deterministically.
        rows.sort(key=lambda r: (-r[5], r[4], r[2], r[3]))
    return groups


def read_cross(text, rows, expected):
    counts = Counter(rows)
    blocks = {}
    lines = records(text, 'i NZ NE SLP Conf TE(RYD) E(RYD) gi iCONF RL(NS) X-sections')
    for row in lines:
        if len(row) != 11:
            raise ValueError(f'Invalid cross-section header: {row}')
        item = level(row[1:8])
        n = int(row[-1])
        if counts[item] != 1 or item in blocks or n <= 0:
            raise ValueError(f'Unmatched, ambiguous or invalid block: {row}')
        points = []
        for _ in range(n):
            photon, sigma = map(float, next(lines))
            if not (math.isfinite(photon) and math.isfinite(sigma)
                    and photon >= 0 and sigma >= 0):
                raise ValueError(f'Invalid cross section: {item}, {photon}, {sigma}')
            points.append(f'  {photon:.6E} {sigma:.3E}\n')
        blocks[item] = points
    if len(blocks) != expected:
        raise ValueError(f'{len(blocks)} cross sections, expected {expected}')
    return blocks


def write_ion(directory, key, rows, blocks):
    levels = [' =======================================\n',
              '      i NZ NE iSLP iLV      TE(RYD)   gi\n',
              ' =======================================\n']
    cross = [' ================================================\n',
             '       I  NZ  NE  ISLP  ILV        E(RYD)      NP\n',
             ' ================================================\n']
    # The new service omits iLV. Use the same within-SLP index in both files.
    index = Counter()
    for i, item in enumerate(rows, 1):
        z, ne, slp, conf, te, binding, g = item
        index[slp] += 1
        v = index[slp]
        weight = f'{g:4.1f}' if g < 100 else f'{g:3d}.'
        line = f' {i:6} {z:2} {ne:2} {slp:4} {v:3} {te:12.5E} {weight}'
        if len(line) != 40:
            raise ValueError(f'Level exceeds fixed field width: {line}')
        levels.append(line + '\n')
        if blocks is not None:
            # Only populated blocks are listed by the new service.
            points = blocks.get(item, ())
            cross.append(f'{i:8}{z:4}{ne:4}{slp:6}{v:5} {-binding:13.5E}{len(points):8}\n')
            cross.extend(points)
    for prefix, data in [('elevel', levels), ('xsectn', cross)]:
        if prefix == 'xsectn' and blocks is None:
            continue
        with (directory / f'{prefix}.{key}.dat').open('x') as stream:
            stream.writelines(data)
            stream.write(data[0])


def build(get):
    root = Path(tempfile.mkdtemp(prefix='topbase-', dir=HERE))
    print(f'New output directory: {root}', flush=True)
    directory = root / 'TOPbase'
    directory.mkdir()
    (root / 'h5').mkdir()
    ions = catalog(get(LIST))
    groups = read_levels(get(LEVELS), ions)
    for key in sorted(ions):
        rows = groups[key]
        blocks = None
        if key not in LEVEL_ONLY:
            blocks = read_cross(get(ions[key][2]), rows, ions[key][1])
        write_ion(directory, key, rows, blocks)
    subprocess.run([HERE.parent / 'src/convert_topbase_h5'], cwd=directory, check=True)
    return root


if __name__ == '__main__':
    with requests.Session() as session:
        def download(path):
            response = session.get(BASE + path, timeout=180)
            response.raise_for_status()
            return response.content.decode('utf-8')
        build(download)
