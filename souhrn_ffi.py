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

# davka = jedna noc / jedna oblast; chyby dalekohledu porovnavame jen v ramci stejne davky
davky = np.array([str(next((r.get("davka", "puvodni") for r in vysledky if r["tic"] == t), "puvodni"))
                  for t in tics]) if len(tics) else np.array([])
davka_hvezdy = {r["tic"]: str(r.get("davka", "puvodni")) for r in vysledky}

# verdikty z kontroly po pixelech (overeni_ffi.py)
verdikty = {}
for soubor in glob.glob(os.path.join(SLOZKA, "overeni", "TIC_*_s*.json")):
    try:
        with open(soubor) as s:
            v = json.load(s)
        verdikty[(str(v["tic"]), round(float(v["cas"]), 1))] = v
    except Exception:
        pass

radky = []
for r in vysledky:
    udal = r.get("udalosti", [])
    silne = [u for u in udal if u["snr"] >= PRAH]
    # vlastnosti cele hvezdy
    hluboke = [u for u in udal if u["hloubka"] > 0.03 and u["snr"] >= PRAH]
    for u in silne:
        stejna = davky == davka_hvezdy[r["tic"]]
        jine = set(tics[(np.abs(casy - u["cas"]) < 0.5) & (tics != r["tic"]) & stejna])
        problemy = [u.get("problem", "")] if u.get("problem") else []
        if len(jine) >= 2:
            problemy.append(f"soucasne u {len(jine)} dalsich hvezd (chyba dalekohledu)")
        podobne = [v for v in udal if v is not u and v["snr"] >= 6 and not v.get("problem")
                   and abs(v["cas"] - u["cas"]) > 1
                   and 0.6 < v["hloubka"] / u["hloubka"] < 1.6
                   and 0.5 <= v["delka_h"] / u["delka_h"] <= 2]
        if hluboke and not problemy:
            problemy.append("hvezda ma jinde zakryty hlubsi nez 3 % (dvojhvezda)")
        if len(podobne) >= 2 and not problemy:
            problemy.append("PERIODICKY: pravidelne poklesy (vetsinou dvojhvezda) - overit overeni_period.py")
        hodn = "; ".join(problemy) if problemy else "KANDIDAT"
        v = verdikty.get((str(r["tic"]), round(u["cas"], 1)))
        pixely = ""
        if v:
            pixely = v.get("verdikt", "")
            if hodn == "KANDIDAT":
                if pixely == "kontrola neprobehla":
                    hodn = "KANDIDAT (kontrola pixelu selhala - prohlednout rucne)"
                else:
                    hodn = "NADEJNY - pokles je na hvezde" if v.get("na_hvezde") else "vyrazen kontrolou pixelu"
        radky.append(dict(
            tic=r["tic"], cas_btjd=round(u["cas"], 3), sektor=u["sektor"],
            hloubka_procent=round(u["hloubka"] * 100, 3), delka_h=u["delka_h"],
            snr=round(u["snr"], 1), snr_lokalni=round(u.get("snr_lokalni", 0), 1),
            sektoru_dat=r.get("sektoru"), zdroj=r.get("autor"), davka=davka_hvezdy[r["tic"]],
            podobne_poklesy=";".join(f"{v['cas']:.2f}" for v in podobne),
            hodnoceni=hodn, pixely=pixely))
# kdyz ma hvezda nekde pravidelne poklesy, jeji ostatni "kandidati" jsou nejspis taky zakryty dvojhvezdy
periodicke = {x["tic"] for x in radky if x["hodnoceni"].startswith("PERIODICKY")}
for x in radky:
    if x["tic"] in periodicke and x["hodnoceni"] == "KANDIDAT":
        x["hodnoceni"] = "hvezda ma jinde pravidelne poklesy (dvojhvezda?)"
poradi = {"NADEJNY": 0, "KANDIDAT": 1, "PERIODICKY": 2}
radky.sort(key=lambda x: (poradi.get(x["hodnoceni"].split(" ")[0].rstrip(":"), 3), -x["snr"]))

pole = ["tic", "cas_btjd", "sektor", "hloubka_procent", "delka_h", "snr", "snr_lokalni", "sektoru_dat",
        "zdroj", "davka", "podobne_poklesy", "hodnoceni", "pixely"]
with open(os.path.join(SLOZKA, "udalosti.csv"), "w", newline="", encoding="utf-8") as s:
    w = csv.DictWriter(s, fieldnames=pole)
    w.writeheader()
    w.writerows(radky)

# kandidati, ktere jeste nikdo neoveril po pixelech (nejvys 8 na beh, nejsilnejsi napred)
k_overeni = []
for x in radky:
    if x["hodnoceni"] == "KANDIDAT" and not x["pixely"] and len(k_overeni) < 8:
        if all(x["tic"] != y["tic"] for y in k_overeni):
            k_overeni.append(x)
with open(os.path.join(SLOZKA, "k_overeni.txt"), "w") as s:
    for x in k_overeni:
        s.write(f"{x['tic']} {x['cas_btjd']} {x['delka_h']} {x['sektor']} {x['hloubka_procent']}\n")

# grafy nechame jen u hvezd, ktere stoji za pohled (setri misto v repozitari)
zajimave = {x["tic"] for x in radky if x["hodnoceni"].split(" ")[0].rstrip(":") in poradi}
for png in glob.glob(os.path.join(SLOZKA, "TIC_*.png")):
    if os.path.basename(png)[4:-4] not in zajimave:
        os.remove(png)

zprac = [r for r in vysledky if not r.get("chyba")]
chyby = {}
for r in vysledky:
    if r.get("chyba"):
        k = r["chyba"].split(":")[0][:60]
        chyby[k] = chyby.get(k, 0) + 1
pocty = {}
for x in radky:
    k = x["hodnoceni"].split(" ")[0].rstrip(":;")
    pocty[k] = pocty.get(k, 0) + 1
umele = [r for r in zprac if "umely_nalezen" in r]
with open(os.path.join(SLOZKA, "souhrn.md"), "w", encoding="utf-8") as s:
    s.write("# Souhrn hledani osamocenych prechodu\n\n")
    s.write(f"- hvezd celkem: {len(vysledky)}, zpracovano: {len(zprac)}, davek: {len(set(davka_hvezdy.values()))}\n")
    s.write(f"- prumerne sektoru dat na hvezdu: {np.mean([r['sektoru'] for r in zprac]) if zprac else 0:.1f}\n")
    for k, v in chyby.items():
        s.write(f"- preskoceno ({k}): {v}\n")
    if umele:
        s.write(f"- KONTROLA: umely prechod nalezen u {sum(r['umely_nalezen'] for r in umele)} z {len(umele)} hvezd\n")
    s.write(f"- silnych poklesu: {len(radky)}\n")
    s.write(f"- NADEJNYCH (prosly i kontrolou pixelu): {pocty.get('NADEJNY', 0)}\n")
    s.write(f"- kandidatu cekajicich na kontrolu pixelu: {pocty.get('KANDIDAT', 0)}\n")
    s.write(f"- vyrazeno kontrolou pixelu: {sum(1 for x in radky if x['hodnoceni'] == 'vyrazen kontrolou pixelu')}\n")
    s.write(f"- periodickych (k overeni): {pocty.get('PERIODICKY', 0)}\n\n")
    s.write("| TIC | cas | hloubka % | delka h | SNR | davka | hodnoceni | pixely |\n|---|---|---|---|---|---|---|---|\n")
    for x in radky[:60]:
        s.write(f"| {x['tic']} | {x['cas_btjd']} | {x['hloubka_procent']} | {x['delka_h']} | "
                f"{x['snr']} | {x['davka']} | {x['hodnoceni']} | {x['pixely'][:80]} |\n")
print(open(os.path.join(SLOZKA, "souhrn.md"), encoding="utf-8").read()[:3000])
