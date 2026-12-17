"""Rebuild the tidy CSVs in data/ from data/raw/. Standard library only."""
import csv, html, json, re
from pathlib import Path

D = Path(__file__).resolve().parent
R = D / "raw"
NS_MAX = 3.0  # components below this (Msun, median) are labelled NS


def write(name, rows):
    with open(D / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    print(f"{name}: {len(rows)} rows")


# ---------------------------------------------------------------- GW mergers
PAR = ["mass_1_source", "mass_2_source", "total_mass_source", "final_mass_source",
       "chirp_mass_source", "chi_eff", "redshift", "luminosity_distance"]
VETOED = {"GW250210_123213", "GW230630_070659"}  # event notes on gwosc.org/GWTC-6.0 and /GWTC-4.0
kind = lambda m: "" if m is None else ("NS" if m < NS_MAX else "BH")
rows = []
for e in json.loads((R / "gwosc_GWTC_cumulative.json").read_text())["events"].values():
    r = dict(name=e["commonName"], catalog=e["catalog.shortName"], gps=e["GPS"],
             has_masses=e["mass_1_source"] is not None, vetoed=e["commonName"] in VETOED,
             type_1=kind(e["mass_1_source"]), type_2=kind(e["mass_2_source"]))
    for p in PAR:
        lo, hi = e[p + "_lower"], e[p + "_upper"]
        r[p] = e[p]
        r[p + "_err_lo"] = None if lo is None else abs(lo)
        r[p + "_err_hi"] = hi
    r.update(snr=e["network_matched_filter_snr"], far_per_yr=e["far"], p_astro=e["p_astro"])
    rows.append(r)
rows.sort(key=lambda r: r["gps"])
write("gw_mergers.csv", rows)

# ---------------------------------------------------------------- EM black holes
em = json.loads((R / "stellar_graveyard_EMdata.json").read_text())
clean = lambda s: s.replace("−", "-").replace("‑", "-").replace("–", "-").strip()


def bh(name, cat, m, lo, hi, status, include, ref, source, note=""):
    return dict(name=name, category=cat, mass=m, mass_lo=lo, mass_hi=hi, status=status,
                include=include, reference=ref, source=source, note=note)


# name -> overrides, each checked against the cited paper or BlackCAT
FIX = {
    "IC 10 X-1": dict(status="lower_limit", mass_lo=None, mass_hi=None, note="minimum mass 23.1+/-2.1 for a 17 Msun WR star (0802.2716); 80 in the graveyard file is a placeholder"),
    "NGC 3201-1": dict(status="lower_limit", mass_lo=None, mass_hi=None, note="minimum mass (M sin i); 80 in the graveyard file is a placeholder"),
    "NGC 3201-2": dict(status="lower_limit", mass_lo=None, mass_hi=None, note="minimum mass (M sin i); 80 in the graveyard file is a placeholder"),
    "VFTS 243": dict(status="lower_limit", mass_lo=None, mass_hi=None, note="at least 9 Msun (2207.07675)"),
    "Swift J1727.8-1613": dict(status="lower_limit", mass=3.12, mass_lo=None, mass_hi=None, note="M > 3.12+/-0.10 (2408.13310); graveyard file plots the limit as a measurement"),
    "Swift J1728.9-3613": dict(status="lower_limit", mass_lo=None, mass_hi=None, note="M > 4.6, from X-ray spectral fitting (2210.13748)"),
    "V723 Mon-c": dict(status="refuted", include=False, note="companion is a luminous subgiant, not a BH (2203.06348)"),
    "Gaia18ajz": dict(note="two solutions: 4.9 +5.4/-2.3 or 11.1 +10.3/-4.7 (2403.09006); 8 is the graveyard file's midpoint"),
    "GRO J0422+32": dict(mass_lo=None, mass_hi=None, note="no uncertainty in the graveyard file; BlackCAT lists 2-15"),
    "GRS 1009-45": dict(mass_lo=None, mass_hi=None, note="no uncertainty in the graveyard file; BlackCAT lists >=4.4"),
    "XTE J1650-500": dict(mass_lo=None, mass_hi=None, note="no uncertainty in the graveyard file; BlackCAT lists <=7.3"),
}
rows = []
for v in em.values():
    if v["type"] != "BH" or v["category"] == "Gaia BH" or v["commonName"].startswith("OGLE-2011"):
        continue
    n = clean(v["commonName"])
    r = bh(n, v["category"], v["mass"], min(v["error_low"], v["error_high"]), max(v["error_low"], v["error_high"]),
           "candidate" if v["special"] == 2 and n not in ("IC 10 X-1", "NGC 300 X-1") else "measured",
           True, v["reference"].strip(), "stellar graveyard EMdata.json")
    r.update(FIX.get(n, {}))
    rows.append(r)
missing = set(FIX) - {r["name"] for r in rows}
assert not missing, missing

# Gaia BH1-26: Gaia DR4 paper, table of solid candidates (M2, last mass column)
gaia = []
for line in (R / "gaia_dr4_bh_table.tex").read_text().splitlines():
    if not re.match(r"BH\d+", line):
        continue
    c = line.split("&")
    n = int(re.match(r"BH(\d+)", c[0])[1])
    m = re.search(r"([\d.]+)\^\{+\+([\d.]+)\}+_\{+-([\d.]+)\}+", c[11])
    val, up, dn = map(float, m.groups())
    g = em[f"Gaia BH{n}"]
    assert abs(g["mass"] - val) < 1e-6, (n, val, g["mass"])  # cross-check
    gaia.append(bh(f"Gaia BH{n}", "Gaia BH", val, round(val - dn, 3), round(val + up, 3), "measured", True,
                   "https://arxiv.org/abs/2612.04279", "Gaia DR4 BH paper, table 'solid' candidates", f"Gaia DR4 {c[1].strip()}"))
assert [g["name"] for g in gaia] == [f"Gaia BH{i}" for i in range(1, 27)]
gaia.append(bh("Gaia BH27", "Gaia BH", 8.9, 8.6, 9.2, "withdrawn_preprint", True,
               "https://arxiv.org/abs/2612.05617", "arXiv:2612.05617v1 abstract",
               "v2 (2026-12-07) withdraws the paper: 'Temporarily withdrawn pending consultation with collaborators'"))
rows += gaia

# Isolated BH OGLE-2011-BLG-0462 / MOA-2011-BLG-191: one object, several analyses
OB, CAT = "OGLE-2011-BLG-0462", "Isolated (microlensing)"
for m, lo, hi, inc, ref, note in [
    (7.15, 6.32, 7.98, True, "2503.07820", "Sahu+2025, 7.15+/-0.83; newest analysis, used as the single plotted point"),
    (7.1, 5.8, 8.4, False, "2201.13296", "Sahu+2022, discovery, 7.1+/-1.3"),
    (3.79, 3.22, 4.41, False, "2202.01903", "Lam+2022, default-weight solution, 3.79 +0.62/-0.57"),
    (2.15, 1.61, 2.82, False, "2202.01903", "Lam+2022, equal-weight solution, 2.15 +0.67/-0.54"),
    (6.03, 4.99, 7.22, False, "2308.03302", "Lam & Lu 2023, re-analysis superseding Lam+2022, 6.03 +1.19/-1.04"),
]:
    rows.append(bh(OB, CAT, m, lo, hi, "measured" if inc else "alternative", inc,
                   "https://arxiv.org/abs/" + ref, "paper", note))
write("em_black_holes.csv", rows)

# ---------------------------------------------------------------- BlackCAT (reference table)
rows = []
for i in range(1, 74):
    t = re.sub(r"<[^>]+>", " ", (R / "blackcat" / f"{i}.html").read_text(errors="replace"))
    t = re.sub(r"\s+", " ", html.unescape(t))
    n = re.search(r"ID# \d+ (.+?) (?:\(|RA )", t)
    m = re.search(r"BH mass \(M 1 \) \[M . ?\] (.{0,90}?)(?:Mass ratio|Inclination|Rot\.|Optical)", t)
    rows.append(dict(id=i, name=n[1] if n else "", dynamically_confirmed="Dynamically confirmed BH" in t,
                     bh_mass_text=m[1].strip() if m else "", url=f"https://www.astro.puc.cl/BlackCAT/info.php?id={i}"))
write("blackcat_transients.csv", rows)

# ---------------------------------------------------------------- neutron stars
ns = {}
key = lambda s: re.sub(r"\s|\\,|\$|\\dagger|\\diamond", "", clean(s)).removeprefix("PSR")
ALIAS = {"J1757-1854a": "J1757-1854", "J1757-1854b": "J1757-1854c", "J1913+1102A": "J1913+1102", "J1913+1102B": "J1913+1102c", "Vel-AX-1": "VelaX-1"}


def add(k, name, cat, m, lo, hi, status, ref, source, note=""):
    ns.setdefault(k, dict(name=name, category=cat, mass=m, mass_lo=lo, mass_hi=hi, status=status,
                          reference=ref, source=source, note=note))


def freire(tok):
    """'1.49(+23/-20)' or '1.33(10)' -> value, low, high"""
    m = re.fullmatch(r"(\d+\.(\d+))\((?:(\d+)|\+(\d+)/-(\d+))\)", clean(tok))
    v, u = float(m[1]), 10 ** -len(m[2])
    up, dn = (int(m[3]),) * 2 if m[3] else (int(m[4]), int(m[5]))
    return v, round(v - dn * u, 7), round(v + up * u, 7)


F = "https://www3.mpifr-bonn.mpg.de/staff/pfreire/NS_masses.html"
for line in (R / "freire_NS_masses.txt").read_text().splitlines():
    if not re.match(r"[JB]\d", line):
        continue  # alternative / outer-companion rows
    t = line.split()
    assert len(t) == 9, t
    n, typ = t[0], t[8]
    dns = typ.endswith("DNS")
    note = "companion may be a massive WD" if typ == "cDNS" else ""
    add(n, n, "DNS" if dns else typ, *freire(t[6]), "measured", F, "Freire NS_masses.txt", note)
    if dns:
        comp = "J0737-3039B" if n == "J0737-3039A" else n + "c"
        add(comp, comp, "DNS", *freire(t[7]), "candidate" if typ == "cDNS" else "measured", F, "Freire NS_masses.txt", note)
for v in em.values():
    if v["type"] == "NS" and "6328149636482597888" not in v["commonName"]:  # = Gaia NS1 (J1432-1021), already listed
        n = clean(v["commonName"]).removeprefix("PSR ")
        k = ALIAS.get(key(n), key(n))
        lo, hi = sorted((v["error_low"], v["error_high"]))
        add(k, "Vela X-1" if k == "VelaX-1" else k if key(n) in ALIAS else n, v["category"], v["mass"], lo, hi,
            "candidate" if v["category"] == "Gaia NS Candidate" else "measured", v["reference"] or "", "stellar graveyard EMdata.json")
SPIDER = {"J0952+0607", "J2215+5135", "B1957+20"}
for f in ("DNS", "MSP", "SLOW", "XOPT"):
    for line in (R / "compose" / f"{f}.dat").read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        m, dn, up, n = line.split(None, 3)
        m, k = float(m), key(n)
        add(k, k, {"MSP": "Recycled Pulsar", "SLOW": "Slow Pulsar", "XOPT": "X-ray/optical"}.get(f, f), m, round(m - float(dn), 6), round(m + float(up), 6),
            "measured", "https://compose.obspm.fr/resources", f"CompOSE {f}.dat", "spider pulsar; model-dependent mass" if k in SPIDER else "")
rows = sorted(ns.values(), key=lambda r: r["mass"])
for r in rows:
    assert r["mass_lo"] <= r["mass"] <= r["mass_hi"], r
write("em_neutron_stars.csv", rows)
