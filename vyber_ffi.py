"""
Vybere hvezdy pro hledani osamocenych prechodu.

Pouziti: python vyber_ffi.py POCET [RA DEC POLOMER]
Vychozi oblast: severni oblast staleho pozorovani TESSu (kolem severniho
ekliptikalniho polu), kde ma kazda hvezda desitky sektoru dat -> nejvetsi
sance zachytit i planetu s dlouhou dobou obehu.

Vybira:
  - hvezdy podobne Slunci (trpaslici, teplota 4000-6500 K), jasnost 10.5-12.5 mag
  - malo okolnich hvezd v pixelu (kontaminace < 10 %) -> mene falesnych poplachu od sousedu
  - zadny TOI ani CTOI (nikdo u nich kandidata nenahlasil)
"""
import csv
import io
import random
import sys
import urllib.request

import datetime
import glob
import os

pocet = int(sys.argv[1])


def oblasti():
    """Pole kolem obou oblasti staleho pozorovani (severni a jizni ekliptikalni pol)."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    seznam = []
    lmc = SkyCoord(80.9, -69.8, unit="deg")
    for pol in (SkyCoord(270.0, 66.56, unit="deg"), SkyCoord(90.0, -66.56, unit="deg")):
        seznam.append(pol)
        for vzd, kroky in ((5.5, 6), (10.5, 12)):
            for k in range(kroky):
                c = pol.directional_offset_by(k * 360 / kroky * u.deg, vzd * u.deg)
                if c.separation(lmc).deg > 7:
                    seznam.append(c)
    return [(round(float(c.ra.deg), 2), round(float(c.dec.deg), 2)) for c in seznam]


if len(sys.argv) >= 5:
    ra, dec, polomer = (float(x) for x in sys.argv[2:5])
else:
    # automaticky: kazdy den jina oblast
    vse = oblasti()
    den = datetime.date.today().toordinal()
    ra, dec = vse[den % len(vse)]
    polomer = 3.5
    print(f"Automaticka oblast {den % len(vse) + 1}/{len(vse)}: RA {ra} Dec {dec}")


def stahni(url):
    req = urllib.request.Request(url, headers={"User-Agent": "hledani-planet"})
    return urllib.request.urlopen(req, timeout=180).read().decode("utf-8", "replace")


zname = set()
for url, sloupec in [
        ("https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv", "TIC ID"),
        ("https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv", "TIC ID")]:
    try:
        r = csv.DictReader(io.StringIO(stahni(url)))
        for radek in r:
            zname.add(str(radek.get(sloupec, "")).strip())
    except Exception as e:
        print("Varovani, seznam se nestahl:", url, e)
print(f"Hvezd s TOI/CTOI: {len(zname)}")
hotove = {os.path.basename(f)[4:-5] for f in glob.glob("vysledky_ffi/json/TIC_*.json")}
for f in glob.glob("hvezdy_ffi*.txt"):
    for r in open(f, encoding="utf-8"):
        r = r.split("#")[0].replace("TIC", "").strip()
        if r:
            hotove.add(r)
print(f"Uz prohledanych hvezd (vynechame): {len(hotove)}")

from astroquery.mast import Catalogs
tab = Catalogs.query_criteria(catalog="Tic", coordinates=f"{ra} {dec}", radius=polomer,
                              Tmag=[10.5, 12.5], Teff=[4000, 6500], objType="STAR")
print(f"Hvezd v oblasti s jasnosti 10.5-12.5: {len(tab)}")
vhodne = []
for r in tab:
    try:
        if str(r["lumclass"]) != "DWARF":
            continue
        kont = float(r["contratio"]) if r["contratio"] is not None else 1.0
        if not (kont < 0.1):
            continue
        tic = str(r["ID"])
        if tic in zname or tic in hotove:
            continue
        vhodne.append((tic, float(r["Tmag"]), float(r["Teff"]), float(r["rad"] or 0), kont))
    except Exception:
        continue
print(f"Vhodnych (trpaslici, kontaminace < 10 %, bez TOI/CTOI): {len(vhodne)}")

random.seed(f"ffi-{ra}-{dec}-{pocet}")
vyber = random.sample(vhodne, min(pocet, len(vhodne)))
with open("hvezdy_ffi.txt", "w", encoding="utf-8") as s:
    s.write(f"# Vyber pro osamocene prechody: RA {ra} Dec {dec} r {polomer} st.\n")
    for tic, tmag, teff, rad, kont in vyber:
        s.write(f"TIC {tic}   # Tmag {tmag:.1f}, Teff {teff:.0f} K, R {rad:.2f} Rslunce, kont {kont:.2f}\n")
print(f"Vybrano {len(vyber)} hvezd do hvezdy_ffi.txt")
