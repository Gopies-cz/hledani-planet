"""Slouci nove vysledky do tabulky v repozitari (aby se dva behy neprepsaly)."""
import csv, os, sys
nove, cil = sys.argv[1], sys.argv[2]
radky, pole = {}, []
for soubor in (cil, nove):                      # nove prepisuji stare
    if os.path.exists(soubor):
        with open(soubor, encoding="utf-8") as s:
            r = csv.DictReader(s)
            pole += [p for p in r.fieldnames if p not in pole]
            for radek in r:
                radky[radek["hvezda"]] = radek
with open(cil, "w", newline="", encoding="utf-8") as s:
    w = csv.DictWriter(s, fieldnames=pole)
    w.writeheader()
    for r in sorted(radky.values(), key=lambda r: -float(r.get("sila_signalu") or 0)):
        w.writerow({k: r.get(k, "") for k in pole})
