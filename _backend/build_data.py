"""Build data.js for the web app from ../data. Needs numpy and astropy."""
import csv, hashlib, html, json, re, sys
from pathlib import Path
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.cosmology import Planck18
from astropy.time import Time

HERE = Path(__file__).resolve().parent
D = HERE / "data"
P = D / "raw" / "positions"
R0 = 8.178  # kpc, Sun to Galactic centre
load = lambda p: list(csv.DictReader(open(p)))
num = lambda s: float(s) if s not in ("", None) else None
rd = lambda v, n: None if v is None else float(f"{v:.{n}g}")


def xyz(ra, dec, d, hms=False):
    """Galactocentric kpc; x from Sun towards the centre, z to the north Galactic pole."""
    c = SkyCoord(ra, dec, unit=(u.hourangle, u.deg) if hms else u.deg).galactic
    l, b = c.l.rad, c.b.rad
    import math as m
    return [-R0 + d * m.cos(b) * m.cos(l), d * m.cos(b) * m.sin(l), d * m.sin(b)]


ses = {r["name"]: (float(r["ra"]), float(r["dec"])) for r in load(P / "sesame.csv") if r["ra"]}
ses["J01326.7+303228"] = (23.1529, 30.5411)  # CXOU J013236.7+303228, from its name
ses["OGLE-2011-BLG-0462"] = (267.9177, -29.8907)
ses["Gaia18ajz"] = (277.5603, -8.2202)
for n in ("NGC 3201-1", "NGC 3201-2"):
    ses[n] = ses["NGC 3201"]

# ------------------------------------------------ curated orbits and distances
# name: (distance kpc, period d, companion mass, companion kind, eccentricity).
# Literature values entered by hand for sources no catalog here covers.
CUR = {
    "IC 10 X-1": (715, 1.455, 35, "Wolf-Rayet star", 0), "NGC 300 X-1": (1880, 1.366, 26, "Wolf-Rayet star", 0),
    "LMC X-1": (50, 3.909, 31.8, "O star", 0), "LMC X-3": (50, 1.7048, 3.6, "B star", 0),
    "M33 X-7": (840, 3.453, 70, "O star", 0), "VFTS 243": (50, 10.403, 25, "O star", .017),
    "Cyg X-1": (2.22, 5.5998, 40.6, "O star", .019), "2MASS J05215658+4359220": (3.1, 83.2, 3.2, "red giant", .005),
    "NGC 3201-1": (4.7, 167.0, .8, "main-sequence star", .61), "NGC 3201-2": (4.7, 2.242, .6, "main-sequence star", .07),
    "OGLE-2011-BLG-0462": (1.52, None, None, None, 0), "Gaia18ajz": (1.2, None, None, None, 0),
    "Gaia NS1": (None, 731, .79, "main-sequence star", .122),
    "4U 1538-52": (6.6, 3.728, 16, "B star", .18), "4U 1608-52": (4.0, .537, .3, "low-mass star", 0),
    "4U 1724-207": (7.5, None, None, None, 0), "4U 1820-30": (8.0, .00793, .07, "helium white dwarf", 0),
    "Cen X-3": (6.4, 2.087, 20, "O star", 0), "Cyg X-2": (9, 9.8445, .6, "low-mass star", 0),
    "EXO 1722-363": (8, 9.740, 14, "B star", 0), "EXO 1745-248": (6.6, None, None, None, 0),
    "Her X-1": (6.1, 1.7002, 2.0, "A star", 0), "KS 1731-260": (7, None, None, None, 0),
    "LMC X-4": (50, 1.4084, 15, "O star", 0), "OAO 1657-415": (7.1, 10.447, 14, "O star", .107),
    "SAX J1748.9-2021": (8.2, .3654, .1, "low-mass star", 0), "SAX J1802.7-2017": (12.4, 4.5696, 22, "B star", 0),
    "SMC X-1": (61, 3.892, 16, "B star", 0), "Vela X-1": (1.9, 8.964, 21, "B star", .09),
    "XTE J1855-026": (10, 6.072, 20, "B star", .04), "XTEJ2123-058": (8.5, .2482, .6, "low-mass star", 0),
    "2S0921-630": (8, 9.006, .35, "low-mass star", 0), "4U1822-371": (6.3, .2321, .4, "low-mass star", 0),
    "J01326.7+303228": (840, 1.732, 11, "O star", 0),
    "J1750-37A": (12.7, 17.334, .6, "white dwarf", .712), "J1807-2500B": (2.6, 9.957, 1.207, "", .747),
    "J1910-5958A": (4.1, .837, .202, "white dwarf", 0), "J0952+0607": (6.3, .2674, .032, "stripped star", 0),
}
ses["J1750-37A"], ses["J1807-2500B"], ses["J1910-5958A"] = ses["NGC 6441"], ses["NGC 6544"], ses["NGC 6752"]
ses["J0952+0607"] = (148.10, 6.12)
# spin periods (s) of X-ray pulsars, entered by hand; radio pulsars take theirs from Freire's list or ATNF
SPIN = {"Her X-1": 1.2377, "Vela X-1": 283.5, "Cen X-3": 4.80, "SMC X-1": .70, "LMC X-4": 13.5, "4U 1538-52": 526, "OAO 1657-415": 37.0,
        "EXO 1722-363": 413.9, "SAX J1802.7-2017": 139.6, "XTE J1855-026": 361, "4U1822-371": .592, "SAX J1748.9-2021": .002262, "J0952+0607": .001414}
APPROX = {"J1856-0039": (284.0, -.65), "J0653+0443": (103.25, 4.717), "J2023+2853": (305.75, 28.883)}

# BlackCAT: position, distance, period (hours) straight from the object pages
BC = {}
for r in load(D / "blackcat_transients.csv"):
    t = re.sub(r"<[^>]+>", " ", (D / "raw/blackcat" / f"{r['id']}.html").read_text(errors="replace"))
    t = re.sub(r"\s+", " ", html.unescape(t)).replace("−", "-")
    pos = re.findall(r"(?<![\d:])[+-]?\d\d:\d\d:[\d.]+", t)[:2]
    dt = re.search(r"Distance \[kpc\] (.*?) ?Distance to the plane", t)[1]
    pt = re.search(r"Orbital period \(P orb \) \[h\] (.*?) ?Peak X-ray", t)[1]
    f = lambda s: (lambda m: float(m[1]) if m else None)(re.match(r"[^\w]*(\d+\.?\d*)(?![\d.]*[A-Za-z])", s))
    BC[r["name"]] = dict(pos=pos, d=f(dt), P=f(pt), id=r["id"], dyn=r["dynamically_confirmed"] == "True")
BC["4U 1630-472 Nor X-1"]["d"] = 8.1      # page gives a range, 4.7-11.5
BC["MAXI J1348-630"]["d"] = 2.2           # page gives ">3 / 2.2"
BC["MAXI J1744-294"]["d"] = R0            # 1 pc from Sgr A*
by_id = {v["id"]: k for k, v in BC.items()}
XRB = {"MAXI J1820+070": 63, "MAXI J1305-704": 53, "MAXI J1348-630": 67, "Swift J1727.8-1613": 71, "SLX 1746-331": 10,
       "V404 Cygni": 15, "4U 1543-47": 3, "GX 339-4": 5, "A0620-00": 7, "H1705-25": 9, "GS 1354-64": 12, "GS 2000+25": 13,
       "GRO J0422+32": 17, "GRO J1655-40": 21, "GRS 1009-45": 19, "GRS 1124-683": 16, "GRS1915+105": 18, "XTE J1118+480": 32,
       "XTE J1550-564": 27, "XTE J1650-500": 33, "XTE J1819-254": 30, "XTE J1859+226": 31, "GRS 1716-249": 20,
       "3A 1524-617": 6, "XTE J1817-330": 42, "XTE J1752-223": 48, "MAXI J1659-152": 49, "MAXI J1803-298": 70,
       "Swift J1357.2-0933": 50, "Swift J1728.9-3613": 66, "Swift J1753.5-0127": 39}
DONOR = {"V404 Cygni": .7, "GX 339-4": 1.1, "GRO J1655-40": 2.0, "XTE J1819-254": 2.9, "4U 1543-47": 2.5, "GRS1915+105": .5, "GS 1354-64": 1.0}

out, used = [], set()


def emit(name, kind, group, pos, mass, dist, status, note="", P=None, e=0, m2=None, comp="", pair=None, approx=False, lo=None, hi=None):
    out.append(dict(n=name, k=kind, g=group, p=[rd(v, 6) for v in pos], m=mass, lo=lo, hi=hi, d=rd(dist, 3), s=status, note=note,
                    P=rd(P, 8), e=rd(e or 0, 4), m2=rd(m2, 4), c=comp, pair=pair, a=int(approx)))


# ------------------------------------------------ Gaia BHs (P, e, M1 from the DR4 paper table)
gpos = {r["source_id"]: r for r in load(P / "gaia_dr4_bh.csv")}
g = {}
for line in (D / "raw/gaia_dr4_bh_table.tex").read_text().splitlines():
    if re.match(r"BH\d+", line):
        c = line.split("&")
        fl = lambda s: float(re.search(r"-?\d+\.?\d*", s.replace("$", ""))[0])
        g["Gaia " + re.match(r"BH\d+", c[0])[0]] = dict(id=c[1].strip(), plx=fl(c[6]), P=fl(c[7]), e=fl(c[9]), m1=fl(c[10]), mg=fl(c[4]))
GAIA_COMP = {"Gaia BH6": "hot subdwarf", "Gaia BH10": "hot subdwarf", "Gaia BH21": "white dwarf", "Gaia BH15": "red giant", "Gaia BH2": "red giant", "Gaia BH3": "giant star"}

for b in load(D / "em_black_holes.csv"):
    if b["include"] != "True":
        continue
    n, kw = b["name"], dict(lo=num(b["mass_lo"]), hi=num(b["mass_hi"]))
    m, st, note = float(b["mass"]), b["status"], b["note"]
    if n == "Gaia BH27":
        emit(n, "BH", "Gaia BH", xyz("17:37:08.5", "24:20:23", .129, True), m, .129, st, note, 16.3 * 365.25, .13, 1.1, "white dwarf", **kw)
    elif n in g:
        q = g[n]; s = gpos[q["id"]]; d = 1 / q["plx"]
        emit(n, "BH", "Gaia BH", xyz(float(s["ra"]), float(s["dec"]), d), m, d, st, "", q["P"], q["e"], q["m1"], GAIA_COMP.get(n, "main-sequence star"), **kw)
    elif n in XRB:
        key = by_id[str(XRB[n])]; used.add(key); q = BC[key]
        d, ap = (q["d"], False) if q["d"] else (8.0, True)
        emit(n, "BH", "X-ray binary", xyz(*q["pos"], d, True), m, d, st, note, q["P"] / 24 if q["P"] else None, 0, DONOR.get(n, .5), "low-mass star" if DONOR.get(n, .5) < 1.5 else "A/F/B star", approx=ap, **kw)
    else:
        d, per, m2, comp, e = CUR[n]
        grp = "Isolated (microlensing)" if per is None else ("Quiescent binary" if n in ("VFTS 243", "2MASS J05215658+4359220", "NGC 3201-1", "NGC 3201-2") else "X-ray binary")
        emit(n, "BH", grp, xyz(*ses[n], d), m, d, st, note, per, e, m2, comp, **kw)
for k, q in BC.items():  # BH transients with a distance but no mass
    if k not in used and q["d"]:
        emit(re.split(r" (?=IL|V\d|N |XTE|IGR|GRS|GRB|SAX|GRO|SRGA|Nor|MAXI J19)", k)[0], "BH", "X-ray transient, mass unknown", xyz(*q["pos"], q["d"], True), None, q["d"], "candidate",
             "BlackCAT lists no mass; drawn at 8 solar masses", q["P"] / 24 if q["P"] else None, 0, .5, "low-mass star")

# ------------------------------------------------ pulsars (ATNF)
db = {}
psr = []
for blk in (P / "atnf_psrcat_2.9.0.db").read_text(errors="replace").split("@-"):
    q = {}
    for line in blk.splitlines():
        t = line.split()
        if len(t) > 1 and line[0] != "#":
            q.setdefault(t[0], t[1])
    if "PSRJ" in q:
        psr.append(q)
        for k in ("PSRJ", "PSRB"):
            if k in q:
                db[q[k]] = q


def adist(q):
    if "DIST_A" in q: return float(q["DIST_A"])
    if "DIST_AMN" in q and "DIST_AMX" in q: return (float(q["DIST_AMN"]) + float(q["DIST_AMX"])) / 2
    for k in ("DIST_DM", "DIST_DM1"):
        if k in q: return float(q[k])


def apos(q, d):
    if "RAJ" in q and "DECJ" in q: return xyz(q["RAJ"], q["DECJ"], d, True)
    if "ELONG" in q and "ELAT" in q:
        c = SkyCoord(float(q["ELONG"]) * u.deg, float(q["ELAT"]) * u.deg, frame="barycentrictrueecliptic").icrs
        return xyz(c.ra.deg, c.dec.deg, d)


def aorb(q):
    P_ = float(q["PB"]) if "PB" in q else (1 / float(q["FB0"]) / 86400 if "FB0" in q else None)
    e = float(q["ECC"]) if "ECC" in q else (float(q.get("EPS1", 0)) ** 2 + float(q.get("EPS2", 0)) ** 2) ** .5
    return P_, e


fre, fre_f = {}, {}
for line in (D / "raw/freire_NS_masses.txt").read_text().splitlines():
    if re.match(r"[JB]\d", line):
        t = line.split()
        fre_f[t[0]] = float(t[1])
        fre[t[0]] = (float(t[2]), float(t[4].split("(")[0]), float(t[7].split("(")[0]), t[8])
gns = {r["source_id"]: r for r in load(P / "gaia_dr3_ns_candidates.csv")}
ns = {r["name"]: r for r in load(D / "em_neutron_stars.csv")}
KIND = {"PSR-WD": "white dwarf", "PSR-MS": "main-sequence star", "DNS": "neutron star", "cDNS": "neutron star or white dwarf"}
massed = set()
for n, r in ns.items():
    base = n[:-1] if n.endswith("c") and n[:-1] in ns else None
    if base or n == "J0737-3039B":
        continue  # drawn with its partner
    kw = dict(lo=float(r["mass_lo"]), hi=float(r["mass_hi"]))
    m, st, note = float(r["mass"]), r["status"], r["note"]
    if n.startswith("Gaia "):
        q = gns[n.split()[1]] if n != "Gaia NS1" else gns["6328149636482597888"]
        d = 1 / float(q["parallax"])
        one = n == "Gaia NS1"
        emit(n, "NS", "Gaia NS" if one else "Gaia NS candidate", xyz(float(q["ra"]), float(q["dec"]), d), m, d, st, note,
             731 if one else float(q["period"]), .122 if one else float(q["eccentricity"]), .79 if one else 1.0, "main-sequence star", **kw)
        continue
    mate = "J0737-3039B" if n == "J0737-3039A" else n + "c"
    pair = dict(n=mate, m=float(ns[mate]["mass"])) if mate in ns else None
    q = db.get(n)
    grp = "Double neutron star" if pair else ("Pulsar binary" if q or n in fre or re.match(r"[JB]\d{4}", n) else "X-ray binary")
    per, e, m2, typ = fre.get(n, (None, 0, None, ""))
    comp = KIND.get(typ, "")
    if q:
        massed.add(q["PSRJ"]); d = adist(q); pos = apos(q, d)
        if per is None:
            per, e = aorb(q)
        ap = False
    elif n in CUR:
        d, p2, mm, c2, e2 = CUR[n]; pos = xyz(*ses[n], d)
        per, e, m2, comp, ap = per or p2, e or e2, m2 or mm, comp or c2 or "", False
        for alt in ("J1750-3703A", "J1807-2459B", "J1910-5959A"):
            if n[:5] == alt[:5]: massed.add(alt)
    else:
        d, ap = 3.0, True; pos = xyz(*APPROX[n], d)
    if pair: m2 = pair["m"]
    sp = fre_f.get(n) and 1 / fre_f[n] or SPIN.get(n) or (q and (float(q["P0"]) if "P0" in q else 1 / float(q["F0"]) if "F0" in q else None))
    if pair and mate in db: pair["sp"] = rd(float(db[mate]["P0"]) if "P0" in db[mate] else 1 / float(db[mate]["F0"]), 7)
    emit(n, "NS", grp, pos, m, d, st, note, per, e, m2 or (.3 if per else None), comp or ("white dwarf" if per else ""), pair, ap, **kw)
    out[-1]["sp"] = rd(sp, 7)

# every other catalogued pulsar, no mass: [name, x, y, z, spin period s, orbital period d]
faint, skipped = [], 0
for q in psr:
    if q["PSRJ"] in massed: continue
    d = adist(q); pos = apos(q, d) if d else None
    if not pos:
        skipped += 1; continue
    P0 = float(q["P0"]) if "P0" in q else (1 / float(q["F0"]) if "F0" in q else None)
    faint.append([q["PSRJ"], *[rd(v, 4) for v in pos], rd(P0, 7), rd(aorb(q)[0], 5)])

# ------------------------------------------------ GW events
T0 = 1126259462.4
Msun_m, Mpc_m = 1476.625, 3.0857e22
gw = []
for r in load(D / "gw_mergers.csv"):
    t = (float(r["gps"]) - T0) / 86400
    if r["has_masses"] != "True":
        gw.append(dict(n=r["name"], t=round(t, 5), far=num(r["far_per_yr"]), pa=num(r["p_astro"]), v=int(r["vetoed"] == "True"))); continue
    m1, m2, z, dl = (float(r[k]) for k in ("mass_1_source", "mass_2_source", "redshift", "luminosity_distance"))
    M, eta = m1 + m2, m1 * m2 / (m1 + m2) ** 2
    # peak |h| of an equal-mass face-on merger is ~0.49 GM/(c^2 D); 0.4 averages over orientation and antenna pattern
    h = .4 * .49 * 4 * eta * M * (1 + z) * Msun_m / (dl * Mpc_m)
    az = int(hashlib.sha256(r["name"].encode()).hexdigest()[:8], 16) / 2**32 * 360  # no sky position in the catalog
    if r["name"] == "GW170817": az = 308.4  # NGC 4993
    gw.append(dict(n=r["name"], t=round(t, 5), m1=m1, m2=m2, mf=num(r["final_mass_source"]), mc=num(r["chirp_mass_source"]), z=z, dl=dl, dc=round(dl / (1 + z), 1),
                   dle=[num(r["luminosity_distance_err_lo"]), num(r["luminosity_distance_err_hi"])], lb=round(Planck18.lookback_time(z).value, 3),
                   chi=num(r["chi_eff"]), snr=num(r["snr"]), h=float(f"{h:.3g}"), az=round(az, 1), c1=r["type_1"], c2=r["type_2"], cat=r["catalog"]))

gals = []
for n, d, rad in (("LMC", 50, 5), ("SMC", 61, 3), ("M31", 770, 25), ("M33", 840, 9), ("NGC 300", 1880, 8), ("IC 10", 715, 2), ("NGC 4993", 40700, 10)):
    gals.append(dict(n=n, p=[rd(v, 5) for v in xyz(*ses[n], d)], d=d, r=rad))
rings = [dict(d=dc, z=round(float(zz), 2), lb=round(float(Planck18.lookback_time(zz).value), 1)) for dc in (100, 200, 500, 1000, 2000, 5000, 10000)
         for zz in [__import__("astropy.cosmology", fromlist=["z_at_value"]).z_at_value(Planck18.comoving_distance, dc * u.Mpc).value]]

smbh = [dict(n=r["name"], alt=r["aliases"], m=float(r["mass"]), lo=num(r["mass_lo"]), hi=num(r["mass_hi"]), d=float(r["comoving_distance_mpc"]) * 1000, z=num(r["redshift"]), p=[rd(v, 5) for v in xyz(float(r["ra"]), float(r["dec"]), float(r["comoving_distance_mpc"]) * 1000)],
             ty=r["host_type"], r=float(r["host_radius_kpc"]), src=r["source"], note=r["note"]) for r in load(D / "supermassive_black_holes.csv")]
(HERE.parent / "html_version" / "data.js").write_text("window.SKY=" + json.dumps(dict(t0=Time(T0, format="gps").unix * 1000, em=out, psr=faint, gw=gw, gal=gals, smbh=smbh, rings=rings), separators=(",", ":")) + ";\n")
import collections
print("EM", len(out), collections.Counter(o["g"] for o in out), "periods", sum(o["P"] is not None for o in out), "approx", [o["n"] for o in out if o["a"]])
print("no period", [o["n"] for o in out if o["P"] is None])
print("pulsars", len(faint), "binary", sum(f[5] is not None for f in faint), "skipped", skipped)
print("GW", len(gw), "with masses", sum("m1" in e for e in gw)); print(rings)
print("h", sorted(((e["h"], e["n"]) for e in gw if "h" in e))[::-1][:6], min(e["h"] for e in gw if "h" in e), "max dc", max(e["dc"] for e in gw if "dc" in e))
print("far from centre", [(o["n"], o["d"]) for o in out if o["d"] > 15])
