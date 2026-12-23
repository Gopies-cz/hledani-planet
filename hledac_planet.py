"""
Hledac planet v datech z dalekohledu TESS (NASA).

Pouziti:
    python hledac_planet.py "WASP-126"      # jedna hvezda
    python hledac_planet.py --seznam hvezdy.txt   # vsechny hvezdy ze seznamu
    python hledac_planet.py --demo          # simulovana hvezda se schovanou planetou

Vysledky (grafy + tabulka) se ukladaji do slozky vysledky/.
Potreba: pip install lightkurve matplotlib numpy astropy
"""
import csv
import os
import sys
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.timeseries import BoxLeastSquares

SLOZKA = "vysledky"
MAX_SEKTORU = 4          # kolik 27dennich useku dat stahnout na hvezdu (vic = pomalejsi)


def stahni_data(nazev):
    import lightkurve as lk
    vysledky = lk.search_lightcurve(nazev, mission="TESS", author="SPOC", exptime=120)
    if len(vysledky) == 0:
        raise ValueError("zadna data z TESSu")
    print(f"  {nazev}: {len(vysledky)} sektoru k dispozici, beru {min(len(vysledky), MAX_SEKTORU)}")
    lc = vysledky[:MAX_SEKTORU].download_all(quality_bitmask="default").stitch()
    lc = lc.remove_nans().remove_outliers(sigma_upper=4, sigma_lower=20)
    lc = orizni_okraje(lc)
    return lc, len(vysledky)


def orizni_okraje(lc, mezera=0.5, orez=0.5):
    """Na okrajich useku dat (pred a po vypadku) byva jas zkresleny -> zahodime 0.5 dne."""
    t = np.asarray(lc.time.value, float)
    zacatky = np.r_[t[0], t[1:][np.diff(t) > mezera]]
    konce = np.r_[t[:-1][np.diff(t) > mezera], t[-1]]
    ok = np.ones(t.size, bool)
    for z, k in zip(zacatky, konce):
        ok &= ~(((t >= z) & (t < z + orez)) | ((t > k - orez) & (t <= k)))
    return lc[ok]


def vyrovnej(lc, maska=None):
    """Odstrani pomale zmeny jasu hvezdy; maska = mista prechodu, ktera se nemaji 'zehlit'."""
    ploche = lc.flatten(window_length=901, mask=maska)
    return np.asarray(ploche.time.value, float), np.asarray(ploche.flux.value, float)


def simulovana_hvezda(seed=1):
    """27 dni mereni po 2 minutach, sum + skryta planeta (perioda 3.7 dne, hloubka 0.3 %)."""
    rng = np.random.default_rng(seed)
    t = np.arange(0, 27, 2 / 60 / 24)
    t = t[(t < 13) | (t > 14)]
    f = 1 + rng.normal(0, 0.0015, t.size)
    perioda, t0, delka, hloubka = 3.7, 1.2, 0.12, 0.003
    faze = ((t - t0 + 0.5 * perioda) % perioda) - 0.5 * perioda
    f[np.abs(faze) < delka / 2] -= hloubka
    return t, f


def hledej(t, f, min_p=0.5, max_p=15):
    sum_odhad = 1.4826 * np.median(np.abs(f - np.median(f)))
    bls = BoxLeastSquares(t, f, dy=np.full(t.size, sum_odhad))
    max_p = min(max_p, (t.max() - t.min()) / 3)      # aspon 3 prechody
    periody = np.exp(np.linspace(np.log(min_p), np.log(max_p), 20000))
    vysl = bls.power(periody, [0.04, 0.06, 0.08, 0.11, 0.15], objective="snr")
    i = int(np.argmax(vysl.power))
    best = dict(perioda=vysl.period[i], t0=vysl.transit_time[i],
                delka=vysl.duration[i], hloubka=vysl.depth[i], snr=vysl.power[i])
    # kontrola: sude a liche prechody by u planety mely byt stejne hluboke
    st = bls.compute_stats(best["perioda"], best["delka"], best["t0"])
    best["hloubka_liche"], best["hloubka_sude"] = st["depth_odd"][0], st["depth_even"][0]
    rozdil = abs(st["depth_odd"][0] - st["depth_even"][0])
    best["liche_sude_sigma"] = rozdil / np.hypot(st["depth_odd"][1], st["depth_even"][1])
    best["v_pulce_sigma"] = st["depth_phased"][0] / st["depth_phased"][1]
    # u dvojhvezdy byva i druhy pokles v pulce obehu; u planety skoro nic
    best["hloubka_v_pulce"] = st["depth_phased"][0]
    best["pocet_prechodu"] = int(np.sum(st["per_transit_count"] > 0))
    return vysl, best


def nakresli(t, f, vysl, b, nazev, soubor):
    fig, ax = plt.subplots(3, 1, figsize=(10, 10))
    ax[0].plot(t, f, ".", ms=1, color="0.4")
    ax[0].set_title(f"{nazev}: jas hvezdy v case")
    ax[0].set_xlabel("cas [dny]")
    ax[1].plot(vysl.period, vysl.power, color="C0", lw=0.8)
    ax[1].axvline(b["perioda"], color="C3", alpha=0.4, lw=4)
    ax[1].set_xscale("log")
    ax[1].set_title("Hledani opakovanych poklesu (vrchol = podezrela perioda)")
    ax[1].set_xlabel("perioda [dny]")
    faze = ((t - b["t0"] + 0.5 * b["perioda"]) % b["perioda"]) - 0.5 * b["perioda"]
    okno = max(12, b["delka"] * 24 * 3)
    ax[2].plot(faze * 24, f, ".", ms=1, color="0.6")
    bins = np.linspace(-okno, okno, 120)
    idx = np.digitize(faze * 24, bins)
    stred = [f[idx == k].mean() if np.any(idx == k) else np.nan for k in range(1, len(bins))]
    ax[2].plot((bins[1:] + bins[:-1]) / 2, stred, color="C3", lw=2)
    ax[2].set_xlim(-okno, okno)
    ax[2].set_title(f"Vsechny prechody na sobe: perioda {b['perioda']:.3f} d, "
                    f"hloubka {b['hloubka']*100:.2f} %, sila signalu {b['snr']:.0f}")
    ax[2].set_xlabel("hodiny od stredu prechodu")
    fig.tight_layout()
    fig.savefig(soubor, dpi=100)
    plt.close(fig)


def zpracuj(nazev, demo=False):
    if demo:
        t, f = simulovana_hvezda()
        sektoru = 1
        vysl, b = hledej(t, f)
    else:
        lc, sektoru = stahni_data(nazev)
        t, f = vyrovnej(lc)
        vysl, b = hledej(t, f)
        # druhe kolo: prechody zakryjeme, aby je vyrovnani neoslabilo, a hledame znovu
        maska = lc.create_transit_mask(period=b["perioda"], transit_time=b["t0"],
                                       duration=b["delka"] * 2)
        t, f = vyrovnej(lc, maska)
        vysl, b = hledej(t, f)
    duvody = []
    if b["snr"] < 12:
        duvody.append("slaby signal")
    if b["pocet_prechodu"] < 3:
        duvody.append("malo prechodu")
    if b["liche_sude_sigma"] > 3:
        duvody.append("liche a sude prechody se lisi (dvojhvezda?)")
    if b["v_pulce_sigma"] > 3:
        duvody.append("druhy pokles v pulce obehu (dvojhvezda?)")
    if b["v_pulce_sigma"] < -5:
        duvody.append("hvezda v pulce obehu zjasni (promenna hvezda?)")
    b["hodnoceni"] = "KANDIDAT - prohlednout graf" if not duvody else "; ".join(duvody)
    jmeno = nazev.replace(" ", "_").replace("/", "_")
    nakresli(t, f, vysl, b, nazev, os.path.join(SLOZKA, jmeno + ".png"))
    print(f"  -> perioda {b['perioda']:.4f} d, hloubka {b['hloubka']*100:.3f} %, "
          f"sila {b['snr']:.1f}")
    return dict(hvezda=nazev, perioda_dny=round(b["perioda"], 5),
                hloubka_procent=round(b["hloubka"] * 100, 4),
                delka_hodin=round(b["delka"] * 24, 2), sila_signalu=round(b["snr"], 1),
                hloubka_liche=round(b["hloubka_liche"] * 100, 4),
                hloubka_sude=round(b["hloubka_sude"] * 100, 4),
                hloubka_v_pulce=round(b["hloubka_v_pulce"] * 100, 4),
                pocet_prechodu=b["pocet_prechodu"],
                hodnoceni=b["hodnoceni"],
                sektoru_celkem=sektoru, chyba="")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    os.makedirs(SLOZKA, exist_ok=True)
    if sys.argv[1] == "--demo":
        hvezdy, demo = ["Simulovana hvezda"], True
    elif sys.argv[1] == "--seznam":
        with open(sys.argv[2], encoding="utf-8") as s:
            hvezdy = [r.split("#")[0].strip() for r in s if r.split("#")[0].strip()]
        demo = False
    else:
        hvezdy, demo = [sys.argv[1]], False

    radky = []
    for h in hvezdy:
        start = time.time()
        try:
            radky.append(zpracuj(h, demo))
        except Exception as e:
            print(f"  {h}: CHYBA {e}")
            radky.append(dict(hvezda=h, chyba=str(e)[:200]))
        print(f"  ({time.time() - start:.0f} s)")

    tabulka = os.path.join(SLOZKA, "kandidati.csv")
    pole = ["hvezda", "perioda_dny", "hloubka_procent", "delka_hodin", "sila_signalu",
            "hloubka_liche", "hloubka_sude", "hloubka_v_pulce", "pocet_prechodu", "hodnoceni",
            "sektoru_celkem", "chyba"]
    stare = {}
    if os.path.exists(tabulka):
        with open(tabulka, encoding="utf-8") as s:
            stare = {r["hvezda"]: r for r in csv.DictReader(s)}
    for r in radky:
        stare[r["hvezda"]] = r
    with open(tabulka, "w", newline="", encoding="utf-8") as s:
        w = csv.DictWriter(s, fieldnames=pole)
        w.writeheader()
        for r in sorted(stare.values(), key=lambda r: -float(r.get("sila_signalu") or 0)):
            w.writerow({k: r.get(k, "") for k in pole})
    print(f"Tabulka: {tabulka}")
