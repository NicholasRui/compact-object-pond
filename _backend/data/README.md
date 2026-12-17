# Compact-object masses

Downloaded 2026-12-16. Masses in solar masses. `python3 build_tables.py` rebuilds the CSVs from `raw/`.

| File | Contents |
|---|---|
| `gw_mergers.csv` | Cumulative GWTC through GWTC-6.0 (O1 to O4c), from GWOSC |
| `em_black_holes.csv` | X-ray binaries, other non-GW BHs, Gaia BH1-27, isolated BH OGLE-2011-BLG-0462 |
| `em_neutron_stars.csv` | Pulsars, double NSs, X-ray binaries, Gaia NS1 and Gaia NS candidates |
| `supermassive_black_holes.csv` | 36 well-known supermassive black holes and their host galaxies (`python3 build_smbh.py`) |
| `blackcat_transients.csv` | All 73 BlackCAT transients with its BH mass text, for cross-checking only |

## Using the tables

- **GW:** filter on `has_masses`. Candidates without source-property estimates have no masses on GWOSC. `*_err_lo` and `*_err_hi` are positive offsets (90% credible). `type_1/2` uses the stellar graveyard convention, NS if the median is below 3; this labels GW190814's 2.6 and GW200210_092254's 2.83 as NS, though their nature is unknown.
- **`vetoed`:** GWOSC lists these two events but flags them as vetoed or likely instrumental. Neither has masses.
- **Final masses:** GW190425, GW230518_125908 and GW230529_181500 have component masses but no final mass.
- **BHs:** filter on `include` to get one row per object. `mass_lo`/`mass_hi` are bounds, not offsets, at whatever confidence level the source quotes. Rows with `status=lower_limit` should be drawn as limits.
- **NSs:** a trailing `c` in a name means the pulsar's companion. Bounds as for BHs.

## Sources

- GWOSC event API, `GWTC` and `GWTC-6.0` (paper: arXiv:2612.23563)
- Stellar graveyard `EMdata.json`, github.com/ageller/LIGO-Virgo-Mass-Plot_v2.0, commit 9cb3045
- Gaia BH1-26: Gaia DR4, arXiv:2612.04279, table of "solid" candidates
- Gaia BH27: arXiv:2612.05617v1 abstract. **v2 withdraws the paper** ("Temporarily withdrawn pending consultation with collaborators")
- OGLE-2011-BLG-0462: Sahu+ 2022 (2201.13296), Sahu+ 2025 (2503.07820), Lam+ 2022 (2202.01903), Lam & Lu 2023 (2308.03302)
- NSs, in order of precedence: P. Freire's NS mass list; stellar graveyard; CompOSE tables
- BlackCAT, astro.puc.cl/BlackCAT (Corral-Santana+ 2016, updated online)

Corrections made to the stellar graveyard values are in `FIX` in `build_tables.py` and in the `note` column.

Supermassive black holes: van den Bosch 2016 (ApJ 831, 134) for nearby galaxies; papers in the `source` column for the rest. Sgr A* and M87* are set in `html_version/app.js`. Host types and radii are rough and only used for drawing.
