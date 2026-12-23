"""
Souhrn hledani osamocenych prechodu ze vsech dilu.

- nacte vysledky_ffi/json/*.json
- KONTROLA CHYB DALEKOHLEDU: kdyz ma pokles ve stejnou chvili vic hvezd,
  je to chyba mereni (rozptylene svetlo, otresy...), ne planeta
- seskupi poklesy u jedne hvezdy s podobnou hloubkou a delkou -> mozna perioda
- zapise vysledky_ffi/udalosti.csv a vysledky_ffi/souhrn.md
"""
import csv
import glob
import json
import os

import numpy as np

PRAH = 7.5
SLOZKA = "vysledky_ffi"

vysledky = []
for soubor in sorted(glob.glob(os.path.join(SLOZKA, "json", "*.json"))):
    with open(soubor) as s:
        vysledky.append(json.load(s))

vsechny = []
for r in vysledky:
    for u in r.get("udalosti", []):
        u = dict(u, tic=r["tic"])
        vsechny.append(u)
casy = np.array([u["cas"] for u in vsechny]) if vsechny else np.array([])
tics = np.array([u["tic"] for u in vsechny])

radky = []
for r in vysledky:
    silne = [u for u in r.get("udalosti", []) if u["snr"] >= PRAH]
    for u in silne:
        jine = set(tics[(np.abs(casy - u["cas"]) < 0.5) & (tics != r["tic"])])
        problemy = [u.get("problem", "")] if u.get("problem") else []
        if len(jine) >= 2:
            problemy.append(f"soucasne u {len(jine)} dalsich hvezd (chyba dalekohledu)")
        # dalsi podobne poklesy u stejne hvezdy (mozne opakovani)
        podobne = [v for v in r["udalosti"] if v is not u and v["snr"] >= 6
                   and abs(v["cas"] - u["cas"]) > 1
                   and 0.6 < v["hloubka"] / u["hloubka"] < 1.6
                   and 0.5 <= v["delka_h"] / u["delka_h"] <= 2]
        radky.append(dict(
            tic=r["tic"], cas_btjd=round(u["cas"], 3), sektor=u["sektor"],
            hloubka_procent=round(u["hloubka"] * 100, 3), delka_h=u["delka_h"],
            snr=round(u["snr"], 1), snr_lokalni=round(u.get("snr_lokalni", 0), 1), sektoru_dat=r.get("sektoru"), zdroj=r.get("autor"),
            podobne_poklesy=";".join(f"{v['cas']:.2f}" for v in podobne),
            hodnoceni="; ".join(problemy) if problemy else "KANDIDAT - prohlednout graf"))
radky.sort(key=lambda x: (not x["hodnoceni"].startswith("KANDIDAT"), -x["snr"]))

pole = ["tic", "cas_btjd", "sektor", "hloubka_procent", "delka_h", "snr", "snr_lokalni", "sektoru_dat", "zdroj",
        "podobne_poklesy", "hodnoceni"]
with open(os.path.join(SLOZKA, "udalosti.csv"), "w", newline="", encoding="utf-8") as s:
    w = csv.DictWriter(s, fieldnames=pole)
    w.writeheader()
    w.writerows(radky)

zprac = [r for r in vysledky if not r.get("chyba")]
chyby = {}
for r in vysledky:
    if r.get("chyba"):
        k = r["chyba"].split(":")[0][:60]
        chyby[k] = chyby.get(k, 0) + 1
kand = [x for x in radky if x["hodnoceni"].startswith("KANDIDAT")]
umele = [r for r in zprac if "umely_nalezen" in r]
with open(os.path.join(SLOZKA, "souhrn.md"), "w", encoding="utf-8") as s:
    s.write("# Souhrn hledani osamocenych prechodu\n\n")
    s.write(f"- hvezd celkem: {len(vysledky)}, zpracovano: {len(zprac)}\n")
    s.write(f"- prumerne sektoru dat na hvezdu: {np.mean([r['sektoru'] for r in zprac]) if zprac else 0:.1f}\n")
    for k, v in chyby.items():
        s.write(f"- preskoceno ({k}): {v}\n")
    if umele:
        s.write(f"- KONTROLA: umely prechod nalezen u {sum(r['umely_nalezen'] for r in umele)} "
                f"z {len(umele)} hvezd (SNR a zbyle body: {', '.join('%.1f [%s]' % (r.get('umely_snr', 0), r.get('umely_zbylo_bodu', '?')) for r in umele)})\n")
    s.write(f"- silnych poklesu: {len(radky)}, z toho kandidatu po kontrolach: {len(kand)}\n\n")
    s.write("| TIC | cas | hloubka % | delka h | SNR | hodnoceni |\n|---|---|---|---|---|---|\n")
    for x in radky[:60]:
        s.write(f"| {x['tic']} | {x['cas_btjd']} | {x['hloubka_procent']} | {x['delka_h']} | "
                f"{x['snr']} | {x['hodnoceni']} |\n")
print(open(os.path.join(SLOZKA, "souhrn.md"), encoding="utf-8").read())
