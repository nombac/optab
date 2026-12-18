"""Download the ground-state curve and compute 423 H2+ bound levels.

Source: F. M. Fernández and J. Garcia, doi:10.5281/zenodo.5044229 (CC BY 4.0).
Output: v, N, positive binding energy in cm^-1 for the 1s sigma_g state.
"""
import hashlib
import io
import zipfile
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.linalg import eigvalsh_tridiagonal

output = Path(__file__).resolve().with_name("h2plus.dat")
if output.exists():
    raise FileExistsError(f"Refusing to overwrite {output}")

url = ("https://zenodo.org/api/records/5044229/files/"
       "javierelpianista/h2p-benchmarks-1.0.zip/content")
print(f"Downloading {url}", flush=True)
with urlopen(url, timeout=90) as response:
    archive = response.read()
if hashlib.sha256(archive).hexdigest() != "72bdb6380d380f3eb90d8fe834664631810665a39432c9a7d62b52799bfa574e":
    raise ValueError("Zenodo archive SHA-256 mismatch")
print(f"Verified SHA-256 ({len(archive)} bytes). Computing levels...", flush=True)
with zipfile.ZipFile(io.BytesIO(archive)) as z:
    key, = [name for name in z.namelist() if name.endswith("/discurves/0_0_1.dat")]
    r, e, _ = np.loadtxt(z.open(key)).T
if len(r) != 110 or r[0] != 0.1 or r[-1] != 100 or not np.isfinite(e).all():
    raise ValueError("Invalid ground-state curve")
curve = make_interp_spline(r, e, k=7)
# Zammit et al. (2017), Table 3. Check the independently determined counts.
nmax = [35, 34, 33, 31, 30, 28, 27, 25, 24, 22, 20, 19, 17, 15, 13, 11, 9, 6, 3, 1]
keys = [(v, n) for v, last in enumerate(nmax) for n in range(last + 1)]


def spectrum(h):
    x = np.linspace(0.1, 100, round(99.9 / h) + 1)[1:-1]
    potential = curve(x) + 1 / x + 0.5  # include proton repulsion, zero at H + H+
    mp = 1836.152
    t = 1 / (mp * h * h)
    levels = {}
    n = 0
    while True:
        u = potential + n * (n + 1) / (mp * x * x)
        if u.min() >= 0:
            break
        if u.min() <= -0.2:
            raise ValueError("Potential outside eigensolver interval")
        energies = eigvalsh_tridiagonal(2*t+u, np.full(len(x)-1, -t),
                                        select="v", select_range=(-0.2, 0), tol=1e-15)
        levels.update({(v, n): -energy*219474.6313632 for v, energy in enumerate(energies)})
        n += 1
    if sorted(levels) != keys:
        raise ValueError(f"Unexpected bound levels at spacing {h}")
    return np.array([levels[key] for key in keys])


# Remove successive even powers of grid spacing by Richardson extrapolation.
data = [spectrum(0.02 / 2**i) for i in range(4)]
for order in range(1, 4):
    data = [y + (y-x)/(4**order-1) for x, y in zip(data, data[1:])]
binding, = data
if not np.all(np.isfinite(binding) & (binding > 0)) or binding[0] != binding.max():
    raise ValueError("Invalid binding energies")
# Zammit et al. (2017), Table 4, Present column. Include electron spin
# and divide the proton nuclear spin weights by four.
temperatures = np.array([1000, 2000, 3150, 5040, 8400, 12600, 16800, 25200])
reference = np.array([26.1, 66.2, 142.1, 361.2, 1024.0, 2043.1, 3009.2, 4546.3])
rot = np.array([n for v, n in keys])
weights = 0.5 * (2*rot+1) * (1+2*(rot % 2))
excitation = (binding[0] - binding) * 1.4387768775039338
q = np.exp(-excitation / temperatures[:, None]) @ weights
for t, value, expected in zip(temperatures, q, reference):
    if round(float(value), 1) != expected:
        raise ValueError(f"Partition function at {t} K: {value}, expected {expected}")
print("Verified all 423 levels and 8 partition function values (Zammit et al. 2017).")
with output.open("x") as out:
    for (v, n), value in zip(keys, binding):
        print(v, n, float(value), file=out)
print(f"Wrote {output}")
