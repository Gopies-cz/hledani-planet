"""
Podrobne overeni jednoho kandidata.

Pouziti: python overeni.py TIC_CISLO PERIODA
Vypise do vysledky/overeni_TIC_<cislo>.txt:
  - co o hvezde vi ExoFOP (TOI/CTOI, poznamky, parametry hvezdy)
  - jestli NASA (SPOC) uz signal automaticky nasla (DV reporty = TCE)
  - jak se hvezda jmenuje v jinych katalozich a jestli neni znama promenna/dvojhvezda (SIMBAD)
  - sousedni hvezdy do 1 arcmin, ktere by mohly signal zpusobit (Gaia)
  - hloubku prechodu zvlast v kazdem sektoru
a nakresli graf vysledky/overeni_TIC_<cislo>.png
"""
import json
import sys
import urllib.request
import warnings

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
tic, perioda = sys.argv[1], float(sys.argv[2])
vystup = open(f"vysledky/overeni_TIC_{tic}.txt", "w", encoding="utf-8")


def pis(*a):
    text = " ".join(str(x) for x in a)
    print(text)
    vystup.write(text + "\n")


def stahni(url):
    req = urllib.request.Request(url, headers={"User-Agent": "hledani-planet"})
    return urllib.request.urlopen(req, timeout=120).read().decode("utf-8", "replace")


pis(f"=== Overeni TIC {tic}: perioda kolem {perioda} d ===\n")

# 1) ExoFOP
pis("--- ExoFOP ---")
ra = dec = tmag = rad_hv = None
try:
    d = json.loads(stahni(f"https://exofop.ipac.caltech.edu/tess/target.php?id={tic}&json"))
    pis("Klice:", list(d.keys()))
    for k, val in d.items():
        pis(f"  {k}:", json.dumps(val, ensure_ascii=False)[:600])
    zakl = d.get("basic_info", {})
    pis("Jmena:", zakl.get("aliases") or d.get("aliases"))
    pis("RA/Dec:", zakl.get("ra"), zakl.get("dec"))
    ra, dec = float(zakl.get("ra")), float(zakl.get("dec"))
    for m in d.get("magnitudes", []):
        if m.get("band") == "TESS":
            tmag = m.get("value")
    pis("Jasnost TESS:", tmag)
    for s in d.get("stellar_parameters", [])[:2]:
        pis("Hvezda:", {k: s.get(k) for k in ("teff", "srad", "mass", "logg", "dist") if k in s})
        rad_hv = rad_hv or s.get("srad")
    pis("TOI:", d.get("tois") or "zadne")
    pis("CTOI:", d.get("ctois") or "zadne")
    pis("Poznamky:", d.get("notes") or d.get("observing_notes") or "zadne")
    pis("Sektory:", d.get("sectors") or zakl.get("sectors"))
except Exception as e:
    pis("ExoFOP chyba:", e)
if ra is None:
    import lightkurve as lk
    m = lk.search_lightcurve(f"TIC {tic}", mission="TESS", author="SPOC", exptime=120)[0].download().meta
    ra, dec, tmag = m.get("RA_OBJ"), m.get("DEC_OBJ"), m.get("TESSMAG")
    rad_hv = m.get("RADIUS")
    pis("Z hlavicky dat: RA", ra, "Dec", dec, "Tmag", tmag, "Teff", m.get("TEFF"), "polomer", rad_hv,
        "kontaminace (CROWDSAP)", m.get("CROWDSAP"))

# 2) DV reporty od NASA (= automaticka detekce TCE)
pis("\n--- Automaticka detekce NASA (SPOC DV) ---")
try:
    from astroquery.mast import Observations
    obs = Observations.query_criteria(target_name=tic, obs_collection="TESS", dataproduct_type="timeseries")
    prod = Observations.get_product_list(obs)
    dv = prod[np.isin(prod["productSubGroupDescription"], ["DVR", "DVS", "DVM", "DVT"])]
    pis("Pocet DV produktu:", len(dv))
    # stahneme jednostrankove souhrny (DVS) a XML s vysledky testu
    chci = dv[np.isin(dv["productSubGroupDescription"], ["DVS", "DVR"])]
    chci = chci[[str(x).endswith((".pdf", ".xml")) and ("dvs" in str(x) or str(x).endswith("dvr.xml"))
                 for x in chci["productFilename"]]]
    st = Observations.download_products(chci, download_dir="/tmp/dv", mrp_only=False)
    import shutil, os, re
    os.makedirs("vysledky/dv", exist_ok=True)
    for cesta in st["Local Path"]:
        cesta = str(cesta)
        if cesta.endswith(".pdf"):
            shutil.copy(cesta, "vysledky/dv/" + os.path.basename(cesta))
        if cesta.endswith(".xml"):
            x = open(cesta, encoding="utf-8", errors="replace").read()
            pis("  XML", os.path.basename(cesta))
            for tag in ["orbitalPeriodInDays", "transitDepthPpm", "planetRadiusEarthRadii",
                        "oddEvenDepthComparisonStatistic", "weakSecondaryStatistic",
                        "maxMesForPlanet", "modelChiSquare", "planetNumber",
                        "centroidTests", "ghostDiagnosticResults", "bootstrap"]:
                for m in re.finditer(r"<[^>]*" + tag + r"[^>]*>", x):
                    pis("     ", m.group(0)[:300])
                    break
    for r in dv[:10]:
        pis("  ", r["productFilename"])
except Exception as e:
    pis("MAST chyba:", e)

# 3) SIMBAD
pis("\n--- SIMBAD (znama promenna nebo dvojhvezda v okoli 1') ---")
try:
    from astroquery.simbad import Simbad
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    if ra is not None:
        sb = Simbad()
        sb.add_votable_fields("otype")
        t = sb.query_region(SkyCoord(ra, dec, unit="deg"), radius=60 * u.arcsec)
        if t is None or len(t) == 0:
            pis("Nic v okoli.")
        else:
            for r in t:
                pis("  ", " | ".join(str(r[c]) for c in t.colnames[:1] + [c for c in t.colnames if "otype" in c.lower()]))
except Exception as e:
    pis("SIMBAD chyba:", e)

# 4) Gaia sousedi
pis("\n--- Gaia: sousedni hvezdy do 63\" (3 pixely TESSu) ---")
try:
    from astroquery.gaia import Gaia
    if ra is not None:
        q = f"""SELECT source_id, phot_g_mean_mag, ruwe,
                DISTANCE(POINT(ra,dec), POINT({ra},{dec}))*3600 AS sep
                FROM gaiadr3.gaia_source
                WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({ra},{dec},{63/3600}))
                ORDER BY phot_g_mean_mag"""
        t = Gaia.launch_job(q).get_results()
        g0 = None
        for r in t:
            g0 = g0 if g0 is not None else (r["phot_g_mean_mag"] if r["sep"] < 3 else None)
        for r in t[:15]:
            dg = (r["phot_g_mean_mag"] - g0) if g0 is not None else float("nan")
            # aby soused zpusobil pokles hloubky D, musel by sam zeslabnout o D*10^(0.4*dG)
            pis(f"   G={r['phot_g_mean_mag']:.2f}  vzdalenost={r['sep']:.1f}\"  rozdil={dg:+.2f} mag  "
                f"RUWE={r['ruwe']:.2f}")
except Exception as e:
    pis("Gaia chyba:", e)

# 5) Hloubka po sektorech + graf
pis("\n--- Hloubka prechodu v jednotlivych sektorech ---")
import lightkurve as lk
sr = lk.search_lightcurve(f"TIC {tic}", mission="TESS", author="SPOC", exptime=120)
lcs = sr.download_all(quality_bitmask="default")
# zpresneni periody, casu prechodu a delky na vsech sektorech
from astropy.timeseries import BoxLeastSquares
cele = lcs.stitch().remove_nans().flatten(window_length=901).remove_outliers(sigma_upper=4, sigma_lower=20)
tt, ff = np.asarray(cele.time.value, float), np.asarray(cele.flux.value, float)
bls = BoxLeastSquares(tt, ff, dy=np.full(tt.size, 1.4826 * np.median(np.abs(ff - np.median(ff)))))
v = bls.power(np.linspace(perioda * 0.995, perioda * 1.005, 4000), np.linspace(0.03, 0.2, 18), objective="snr")
i = int(np.argmax(v.power))
perioda, t0, delka_h = float(v.period[i]), float(v.transit_time[i]), float(v.duration[i] * 24)
pis(f"Zpresneno: perioda {perioda:.6f} d, T0 {t0:.4f} (BTJD), delka {delka_h:.2f} h, "
    f"hloubka {v.depth[i]*100:.3f} %, sila {v.power[i]:.1f}")
pis(f"Pocet sektoru s daty: {len(lcs)}")
fig, osy = plt.subplots(1, len(lcs) + 1, figsize=(5 * (len(lcs) + 1), 4.5), sharey=True)
vse_t, vse_f = [], []
for i, lc in enumerate(lcs):
    lc = lc.remove_nans().normalize()
    maska = lc.create_transit_mask(period=perioda, transit_time=t0, duration=delka_h / 24 * 2)
    lc = lc.flatten(window_length=901, mask=maska).remove_outliers(sigma_upper=4, sigma_lower=20)
    t, f = np.asarray(lc.time.value, float), np.asarray(lc.flux.value, float)
    faze = ((t - t0 + 0.5 * perioda) % perioda) - 0.5 * perioda
    uvnitr = np.abs(faze) < delka_h / 24 / 4
    venku = np.abs(faze) > delka_h / 24
    hl = (np.median(f[venku]) - np.mean(f[uvnitr])) * 100
    chyba = np.std(f[venku]) / np.sqrt(uvnitr.sum()) * 100
    pis(f"Sektor {lc.sector}: hloubka {hl:.3f} +- {chyba:.3f} %  (bodu v prechodu: {uvnitr.sum()})")
    osy[i].plot(faze * 24, f, ".", ms=1, color="0.7")
    b = np.linspace(-8, 8, 65)
    idx = np.digitize(faze * 24, b)
    osy[i].plot((b[1:] + b[:-1]) / 2, [np.mean(f[idx == k]) if np.any(idx == k) else np.nan
                                      for k in range(1, len(b))], color="C3", lw=2)
    osy[i].set_xlim(-8, 8)
    osy[i].set_title(f"Sektor {lc.sector}: {hl:.3f} %")
    osy[i].set_xlabel("hodiny od stredu")
    vse_t.append(faze), vse_f.append(f)
faze, f = np.concatenate(vse_t), np.concatenate(vse_f)
b = np.linspace(-8, 8, 97)
idx = np.digitize(faze * 24, b)
osy[-1].plot(faze * 24, f, ".", ms=1, color="0.8")
osy[-1].plot((b[1:] + b[:-1]) / 2, [np.mean(f[idx == k]) if np.any(idx == k) else np.nan
                                   for k in range(1, len(b))], color="k", lw=2)
osy[-1].set_xlim(-8, 8)
osy[-1].set_title("Vsechny sektory")
osy[0].set_ylim(np.percentile(f, 0.5), np.percentile(f, 99.5))
fig.suptitle(f"TIC {tic}: perioda {perioda} d")
fig.tight_layout()
fig.savefig(f"vysledky/overeni_TIC_{tic}.png", dpi=100)

if rad_hv:
    try:
        rp = np.sqrt(v.depth[i]) * float(rad_hv) * 109.1
        pis(f"Odhad velikosti objektu: {rp:.1f} x Zeme (hvezda {float(rad_hv):.2f} x Slunce)")
    except Exception:
        pass
pis("\nHotovo.")
vystup.close()
