"""
Vybere hvezdy, u kterych NASA zatim zadneho kandidata na planetu neoznacila.

Pouziti:  python vyber_hvezd.py SEKTOR POCET
  - vezme hvezdy, ktere TESS v danem sektoru meril kazde 2 minuty
  - vyradi vsechny, ktere uz jsou v seznamu kandidatu TESS (TOI, ExoFOP)
  - vyradi hvezdy, ktere uz mame ve vysledcich
  - nahodne vybere POCET hvezd s jasnosti 9-12 mag a zapise je do hvezdy.txt
"""
import csv
import io
import os
import random
import sys
import urllib.request

sektor, pocet = int(sys.argv[1]), int(sys.argv[2])


def stahni(url):
    req = urllib.request.Request(url, headers={"User-Agent": "hledani-planet"})
    return urllib.request.urlopen(req, timeout=180).read().decode("utf-8", "replace")


toi = stahni("https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv")
zname = {r["TIC ID"].strip() for r in csv.DictReader(io.StringIO(toi))}
print(f"Znamych kandidatu (TOI): {len(zname)} hvezd")

hotove = set()
if os.path.exists("vysledky/kandidati.csv"):
    with open("vysledky/kandidati.csv", encoding="utf-8") as s:
        hotove = {r["hvezda"].replace("TIC", "").strip() for r in csv.DictReader(s)}

seznam = stahni(f"https://tess.mit.edu/public/target_lists/2m/all_targets_S{sektor:03d}_v1.csv")
vhodne = []
for radek in seznam.splitlines():
    pole = [p.strip() for p in radek.split(",")]
    if len(pole) < 4 or not pole[0].isdigit():
        continue                       # komentare a hlavicka
    tic, tmag = pole[0], float(pole[3])
    if 9 <= tmag <= 12 and tic not in zname and tic not in hotove:
        vhodne.append((tic, tmag))
print(f"Sektor {sektor}: {len(vhodne)} vhodnych hvezd bez kandidata")

random.seed(f"sektor-{sektor}-{len(hotove)}")
vyber = random.sample(vhodne, min(pocet, len(vhodne)))
with open("hvezdy.txt", "w", encoding="utf-8") as s:
    s.write(f"# Automaticky vyber: sektor {sektor}, hvezdy bez kandidata na planetu\n")
    for tic, tmag in vyber:
        s.write(f"TIC {tic}   # jasnost {tmag:.1f} mag\n")
print(f"Vybrano {len(vyber)} hvezd do hvezdy.txt")
