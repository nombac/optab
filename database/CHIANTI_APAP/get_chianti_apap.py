"""Build the supplementary bound-bound data for the audited Kurucz gaps."""
import csv
import gzip
import hashlib
from pathlib import Path
import re
import tempfile
from urllib.request import urlopen

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
H5 = HERE.parent / "h5"
ELEMENTS = "- h he li be b c n o f ne na mg al si p s cl ar k ca sc ti v cr mn fe co ni cu zn".split()


def fetch(name, url, digest):
    path = HERE / "raw" / name
    if path.exists():
        data = path.read_bytes()
    else:
        with urlopen(url, timeout=120) as response:
            data = response.read()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"{name}: SHA-256 mismatch at {url}")
    if not path.exists():
        with path.open("xb") as out:
            out.write(data)
    return data


def parity(config):
    total = 0
    for term in re.sub(r"\([^)]*\)", "", config).replace(" ", ".").split("."):
        orbital, count = re.fullmatch(r"\d+([spdfghiklmno])(\d*)", term).groups()
        total += "spdfghiklmno".index(orbital) * int(count or "1")
    return total % 2


def dipole(p, J, i, j):
    return (p[i] != p[j]) & (abs(J[i]-J[j]) <= 1) & (J[i]+J[j] >= 1)


def chianti(row, ip):
    ion = row["ion"]

    def records(ext, digest):
        data = fetch(ion + ext, row["url"] + ext, digest)
        lines = data.decode("latin1").splitlines()
        return lines[:next(k for k, line in enumerate(lines) if line.strip() == "-1")]

    levels = records(".elvlc", row["sha256"])
    p = np.array([parity(s[7:37].strip()) for s in levels])
    J, obs, theory = np.array([[s[52:57], s[57:72], s[72:87]] for s in levels], float).T
    e = np.where(obs == -1, theory, obs)
    lines = records(".wgfa", row["wgfa_sha256"])
    lo, up, wave, gf, A = np.array([
        [s[:5], s[5:10], s[10:25], s[25:40], s[40:55]] for s in lines
    ], float).T
    i, j = lo.astype(int)-1, up.astype(int)-1
    bound = e < ip
    keep = bound[i] & bound[j]
    i, j, wave, gf, A = (x[keep] for x in (i, j, wave, gf, A))
    good = dipole(p, J, i, j) & (wave != 0)
    if ion in ("fe_18", "fe_25"):
        # Retain only the audited Fe XVIII and Fe XXV subsets for absorption.
        gf_a = 1.49919e-16 * (2*J[j]+1) * wave**2 * A
        good &= (gf > 0) & (abs(gf-gf_a) <= 0.01*gf_a)
        good &= abs((e[j]-e[i])*abs(wave)/1e8-1) <= 0.01
    return pack(e, J, bound, i, j, A, good, gf, 1e8/abs(wave[good]))


def adas_number(field):
    return float(field[:-3] + "e" + field[-3:])


def apap(row):
    ion = row["ion"]
    raw = fetch(ion + ".gz", row["url"], row["sha256"])
    lines = gzip.decompress(raw).decode("latin1").splitlines()
    ip = float(lines[0].split("(")[0].split()[-1])
    end = next(k for k, line in enumerate(lines) if line.strip() == "-1")
    levels = lines[1:end]
    start = 32 if ion == "fe_14" else 29
    J = np.array([float(s[start:start+4]) for s in levels])
    e = np.array([float(s.split("{")[0].split()[-1]) for s in levels])
    p = []
    for s in levels:
        config = s[5:24].lower().split("(")[0].replace(" ", "")
        terms = re.findall(r"[1-9][spdfghik][1-9]?(?=[1-9][spdfghik]|$)", config)
        if not terms or "".join(terms) != config:
            raise ValueError(f"{ion}: invalid configuration {config}")
        p.append(parity(".".join(terms)))
    rows = []
    for s in lines[end+2:]:
        if s.strip() == "-1":
            break
        i, j = int(s[4:8])-1, int(s[:4])-1
        if e[j] < ip and e[i] < ip:
            rows.append((i, j, adas_number(s[8:16]), adas_number(s.rstrip()[-8:])))
    i, j, A, born = np.array(rows).T
    i, j = i.astype(int), j.astype(int)
    wn = e[j]-e[i]
    gf = abs(born)*wn/(4*109737.316)
    gf_a = 1.49919*(2*J[j]+1)*A/wn**2
    # Some ADF04 tables encode dipole transitions with a negative Born limit.
    good = dipole(np.array(p), J, i, j) & ((born < 0) if (born < 0).any() else (born > 0))
    good &= abs(gf_a-gf) <= 0.01*gf
    return pack(e, J, e < ip, i, j, A, good, gf, wn[good])


def pack(e, J, bound, i, j, A, good, gf, wn):
    # Use all bound radiative branches in both lifetimes before selecting lines.
    if not np.isfinite(A).all() or (A < 0).any():
        raise ValueError("Invalid radiative rate")
    rate = np.bincount(j, weights=A, minlength=len(e))
    widths = rate[i[good]] + rate[j[good]]
    return e[bound], 2*J[bound]+1, wn, e[i[good]], gf[good], widths


def build(db, nist, rows):
    codes = []
    trans = db.create_group("trans")
    size = sum(int(row["lines"]) for row in rows)
    if len(rows) != 152 or size != 2918633:
        raise ValueError("Unexpected ion or line count in sources.csv")
    trans["nlines"] = np.array([size], "i8")
    trans["chunk0"] = np.array([131072], "i4")
    for name, dtype in zip(("wnum", "lowe", "gfva", "gm_0", "code"), ("f8", "f8", "f4", "f4", "i4")):
        trans.create_dataset(name, (size,), dtype=dtype)
    offset = 0
    for row in rows:
        ion = row["ion"]
        symbol, stage = ion.split("_")
        z, q = ELEMENTS.index(symbol), int(stage)-1
        code = 100*z+q
        spec = nist[f"prop/{z:03}.{q:02}"]
        ip, mass = spec["eneion"][0], spec["mass"][0]
        print(ion, row["source"], row["lines"], flush=True)
        if row["source"] == "CHI":
            data = chianti(row, ip)
        elif row["source"] == "APAP":
            data = apap(row)
        else:
            raise ValueError(f"{ion}: unknown source")
        e, deg, wn, low, gf, rad = data
        if (len(e) != int(row["levels"]) or len(wn) != int(row["lines"])
                or not np.isfinite(e+deg).all() or e.min() != 0 or (deg <= 0).any()
                or (deg != np.round(deg)).any() or not np.isfinite(ip+mass) or mass <= 0
                or not np.isfinite(wn+low).all() or (wn <= 0).any() or (low < 0).any()
                or (low+wn >= ip).any()):
            raise ValueError(f"{ion}: invalid levels, transitions or counts")
        for values in (gf.astype("f4"), rad.astype("f4")):
            if not np.isfinite(values).all() or (values <= 0).any():
                raise ValueError(f"{ion}: invalid gf or damping")
        codes.append(code)
        prop = db.create_group(f"prop/{code:05}")
        prop.attrs["source"] = row["source"]
        prop["mass"] = np.array([mass], "f8")
        prop["nstates"] = np.array([len(e)], "i4")
        prop["ene"] = e
        prop["gtot"] = deg.astype("i4")
        end = offset + len(wn)
        for key, values in zip(("wnum", "lowe", "gfva", "gm_0", "code"), (wn, low, gf, rad, code)):
            trans[key][offset:end] = values
        offset = end
    db["prop/codes"] = np.array(codes, "i4")


if __name__ == "__main__":
    target = H5 / "CHIANTI_APAP.h5"
    if target.exists():
        raise FileExistsError(target)
    (HERE / "raw").mkdir(exist_ok=True)
    with (HERE / "sources.csv").open() as source, h5py.File(H5 / "NIST.h5", "r") as nist:
        with tempfile.TemporaryDirectory(dir=H5) as tmp:
            path = Path(tmp) / target.name
            with h5py.File(path, "x") as db:
                build(db, nist, list(csv.DictReader(source)))
            target.hardlink_to(path)
