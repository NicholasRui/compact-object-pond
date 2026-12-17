"""Write supermassive_black_holes.csv. Nearby masses, distances and positions: van den Bosch 2016 (ApJ 831, 134; VizieR table in raw/smbh/).
Quasars and record holders: papers named in `source`. host_type and host_radius_kpc only steer the cartoons and are rough."""
import csv
from pathlib import Path
from astropy.cosmology import Planck18
D = Path(__file__).parent
rows = {}
for l in open(D / "raw/smbh/van_den_bosch_2016.tsv"):
    f = [x.strip() for x in l.rstrip("\n").split("\t")]
    if len(f) > 20 and f[0].isdigit(): rows.setdefault(f[1], f)
# table name: (name, aliases, host type, host radius kpc, redshift if cosmological). Types: s spiral, b barred, e elliptical, l lenticular, d dusty elliptical; j = jets
NEAR = {"NGC0224": ("Andromeda (M31)", "m31* ngc 224", "s", 25), "NGC3031": ("M81", "bode's galaxy m81* ngc 3031", "s", 14), "NGC5128": ("Centaurus A", "ngc 5128 cen a", "dj", 18),
  "NGC4594": ("Sombrero (M104)", "ngc 4594", "l", 15), "NGC4258": ("M106", "ngc 4258 maser", "b", 20), "Circinus": ("Circinus Galaxy", "eso 97-g13", "s", 8), "NGC1275": ("Perseus A", "ngc 1275 3c 84", "dj", 40),
  "NGC4889": ("NGC 4889", "coma cluster caldwell 35", "e", 50), "CygnusA": ("Cygnus A", "3c 405", "ej", 45, .0561), "NGC1068": ("M77", "ngc 1068 cetus a", "b", 15), "NGC1600": ("NGC 1600", "", "e", 35),
  "NGC4472": ("M49", "ngc 4472", "e", 30), "NGC4649": ("M60", "ngc 4649", "e", 22), "NGC4374": ("M84", "ngc 4374 3c 272.1", "ej", 18), "NGC1399": ("NGC 1399", "fornax cluster", "e", 25), "NGC1316": ("Fornax A", "ngc 1316", "d", 30),
  "NGC3115": ("Spindle (NGC 3115)", "caldwell 53", "l", 10), "NGC3379": ("M105", "ngc 3379", "e", 10), "NGC0221": ("M32", "ngc 221", "e", 2), "NGC1277": ("NGC 1277", "relic galaxy", "l", 6), "NGC4151": ("NGC 4151", "eye of sauron seyfert", "b", 14),
  "NGC3842": ("NGC 3842", "leo cluster", "e", 45), "A1836BCG": ("Abell 1836 BCG", "", "e", 40, .0363), "IC1459": ("IC 1459", "", "e", 20), "NGC6251": ("NGC 6251", "", "ej", 35), "3C120": ("3C 120", "", "lj", 15), "NGC4395": ("NGC 4395", "dwarf", "s", 8),
  "PG1226+023": ("3C 273", "pg 1226+023 quasar", "qj", 30, .1583)}
# name, aliases, ra, dec, redshift, mass, lo, hi, type, radius, source, note
FAR = [("Holmberg 15A", "holm 15a abell 85", 10.46029, -9.30313, .0555, 2.16e10, 1.98e10, 2.39e10, "e", 60, "Liepold+ 2025 (2501.01493)", "An earlier study found 40 billion solar masses."),
  ("TON 618", "quasar", 187.10402, 31.47712, 2.219, 4.07e10, None, None, "q", 30, "Ge+ 2019 (1903.08830)", "Mass from emission-line widths. An older estimate is 66 billion solar masses."),
  ("OJ 287", "blazar", 133.70365, 20.10851, .306, 1.84e10, None, None, "qj", 30, "Orbit model; disputed by Komossa+ 2023", "May be two supermassive black holes orbiting each other. Another study finds only about 100 million solar masses."),
  ("J0529-4351", "smss brightest quasar", 82.31586, -43.86446, 3.962, 1.7e10, None, None, "q", 25, "Wolf+ 2024 (2402.15101)", "The most luminous quasar known when found. Mass from emission-line widths, and possibly much lower."),
  ("ULAS J1120+0641", "quasar", 170.0061, 6.68994, 7.085, 1.35e9, None, None, "q", 10, "Mg II estimate quoted in 2507.13489", "Estimates range from 1 to 2.6 billion solar masses."),
  ("ULAS J1342+0928", "quasar", 205.53375, 9.47739, 7.54, 7.8e8, None, None, "q", 10, "Banados+ 2018 (1712.01860)", "Seen about 700 million years after the Big Bang."),
  ("J0313-1806", "quasar", 48.43267, -18.11011, 7.642, 1.6e9, 1.2e9, 2.0e9, "q", 10, "Wang+ 2021 (2101.03179)", "Seen about 670 million years after the Big Bang."),
  ("GN-z11", "", 189.10605, 62.24205, 10.6, 1.6e6, 8e5, 3.2e6, "i", 2, "Maiolino+ 2024", "Seen about 430 million years after the Big Bang. Another study argues for at least 11 million solar masses.")]
out = []
sig = lambda v: float(f"{v:.3g}")
for k, v in NEAR.items():
    f = rows[k]; z = v[4] if len(v) > 4 else None; m, hi, lo = float(f[5]), float(f[6]), float(f[7])
    d = float(f[3]) if z is None else Planck18.comoving_distance(z).value
    out.append([v[0], v[1], float(f[-2]), float(f[-1]), z, round(d, 2), sig(10**m), sig(10**(m - lo)), sig(10**(m + hi)), v[2], v[3], f"van den Bosch 2016, method: {f[19]}", ""])
for n, a, ra, de, z, m, lo, hi, ty, r, src, note in FAR:
    out.append([n, a, ra, de, z, round(Planck18.comoving_distance(z).value, 2), m, lo, hi, ty, r, src, note])
with open(D / "supermassive_black_holes.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow("name aliases ra dec redshift comoving_distance_mpc mass mass_lo mass_hi host_type host_radius_kpc source note".split()); w.writerows(out)
print(len(out))
