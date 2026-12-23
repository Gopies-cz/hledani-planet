"""
Overeni hvezd s pravidelne se opakujicimi poklesy v FFI datech.

Pouziti: python overeni_period.py TIC [TIC ...]
Pro kazdou hvezdu: najde periodu (BLS), slozi data a zkontroluje
  - liche vs. sude prechody (u dvojhvezdy casto ruzne hluboke)
  - druhy pokles v pulce obehu (zakryt druhe hvezdy)
  - tvar: "V" (dvojhvezda, tecny zakryt) vs. "U" s plochym dnem (planeta)
  - odhad velikosti telesa z hloubky a polomeru hvezdy
  - SIMBAD: neni hvezda uz znama jako dvojhvezda/promenna?
Vystup: vysledky_ffi/overeni/perioda_TIC_<tic>.png a .txt
"""
import os
import sys
import warnings

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.timeseries import BoxLeastSquares

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hledac_ffi as h

os.makedirs("vysledky_ffi/overeni", exist_ok=True)


def binuj(x, y, hrany):
    idx = np.digitize(x, hrany)
    return (hrany[1:] + hrany[:-1]) / 2, np.array(
        [np.median(y[idx == k]) if np.sum(idx == k) >= 3 else np.nan for k in range(1, len(hrany))])


for tic in sys.argv[1:]:
    zaklad = f"vysledky_ffi/overeni/perioda_TIC_{tic}"
    out = open(zaklad + ".txt", "w", encoding="utf-8")

    def pis(*a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True)
        out.write(s + "\n")

    pis(f"=== TIC {tic} ===")
    try:
        from astroquery.mast import Catalogs
        tt = Catalogs.query_criteria(catalog="Tic", ID=int(tic))
        r_hv = float(tt["rad"][0]) if tt["rad"][0] else 1.0
        ra, dec = float(tt["ra"][0]), float(tt["dec"][0])
        pis("Hvezda:", {c: str(tt[c][0]) for c in ("Tmag", "Teff", "rad", "mass", "d", "contratio")})
    except Exception as e:
        r_hv, ra, dec = 1.0, None, None
        pis("TIC chyba", e)
    try:
        from astroquery.simbad import Simbad
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        sb = Simbad()
        sb.add_votable_fields("otype")
        q = sb.query_region(SkyCoord(ra, dec, unit="deg"), radius=30 * u.arcsec)
        if q is None or len(q) == 0:
            pis("SIMBAD: nic do 30\"")
        else:
            for rr in q:
                pis("SIMBAD:", " | ".join(str(rr[c]) for c in q.colnames if c.lower() in ("main_id", "otype", "otype_s", "otype_v")))
    except Exception as e:
        pis("SIMBAD chyba", e)

    data, chyba = h.stahni(tic)
    if data is None:
        pis("Data:", chyba)
        continue
    lcs, autor = data
    t, f, s = h.priprav(lcs)
    ok, ploche, _ = h.vyrovnej(t, f, s)
    t, f = t[ok], ploche[ok]
    # zhustit na 20min prumery (rychlejsi hledani, stejna informace pro prechody 2+ h)
    b = np.floor(t / (20 / 1440)).astype(np.int64)
    _, inv, n = np.unique(b, return_inverse=True, return_counts=True)
    t = np.bincount(inv, weights=t) / n
    f = np.bincount(inv, weights=f) / n
    pis(f"Bodu po zhusteni: {t.size}")
    sig = 1.4826 * np.median(np.abs(f - np.median(f)))
    bls = BoxLeastSquares(t, f, dy=np.full(t.size, sig))
    periody = np.exp(np.linspace(np.log(0.5), np.log(20), 25000))
    v = bls.power(periody, [0.05, 0.08, 0.12, 0.18, 0.25], objective="snr")
    i = int(np.argmax(v.power))
    P, t0, D = float(v.period[i]), float(v.transit_time[i]), float(v.duration[i])
    st = bls.compute_stats(P, D, t0)
    # zkusime i dvojnasobnou periodu (dvojhvezda se dvema podobnymi zakryty)
    st2 = bls.compute_stats(2 * P, D, t0)
    hl = float(v.depth[i])
    pis(f"Perioda {P:.5f} d, delka {D*24:.2f} h, hloubka {hl*100:.3f} %, sila {v.power[i]:.1f}")
    lo, so = st["depth_odd"], st["depth_even"]
    pis(f"Liche: {lo[0]*100:.3f} +- {lo[1]*100:.3f} %, sude: {so[0]*100:.3f} +- {so[1]*100:.3f} %  "
        f"-> rozdil {abs(lo[0]-so[0])/np.hypot(lo[1], so[1]):.1f} sigma")
    ph = st["depth_phased"]
    pis(f"V pulce obehu: {ph[0]*100:.3f} +- {ph[1]*100:.3f} %  ({ph[0]/ph[1]:.1f} sigma)")
    rp = np.sqrt(max(hl, 0)) * r_hv * 109.1
    pis(f"Odhad velikosti: {rp:.1f} x Zeme ({rp/11.2:.2f} x Jupiter), hvezda {r_hv:.2f} Rslunce")
    faze = ((t - t0 + 0.5 * P) % P) - 0.5 * P
    cyklus = np.round((t - t0) / P).astype(int)
    # tvar: hloubka ve stredu vs. v pulce delky prechodu
    stred = np.abs(faze) < D * 0.15
    kraj = (np.abs(faze) > D * 0.25) & (np.abs(faze) < D * 0.4)
    if stred.sum() > 5 and kraj.sum() > 5:
        pomer = (1 - np.median(f[kraj])) / max(1 - np.median(f[stred]), 1e-9)
        pis(f"Tvar: kraje maji {pomer*100:.0f} % hloubky stredu (planeta U ~ 80-100 %, "
            f"V-tvar dvojhvezdy ~ 30-60 %)")
    fig, ax = plt.subplots(2, 2, figsize=(13, 8))
    okno = max(3 * D * 24, 8)
    for k, (m, nazev, barva) in enumerate([(cyklus % 2 == 0, "sude", "C0"), (cyklus % 2 == 1, "liche", "C1")]):
        ax[0, 0].plot(faze[m] * 24, f[m], ".", ms=1, color=barva, alpha=0.3)
        x, y = binuj(faze[m] * 24, f[m], np.linspace(-okno, okno, 80))
        ax[0, 0].plot(x, y, color=barva, lw=2, label=nazev)
    ax[0, 0].set_xlim(-okno, okno)
    ax[0, 0].legend()
    ax[0, 0].set_title(f"Prechody slozene: P={P:.4f} d, hloubka {hl*100:.2f} %")
    ax[0, 0].set_xlabel("hodiny")
    f2 = ((t - t0) % P) / P
    f2[f2 > 0.75] -= 1
    ax[0, 1].plot(f2, f, ".", ms=0.5, color="0.6")
    x, y = binuj(f2, f, np.linspace(-0.25, 0.75, 200))
    ax[0, 1].plot(x, y, color="k", lw=1.5)
    ax[0, 1].set_title("Cely obeh (druhy pokles u 0.5 = dvojhvezda)")
    ax[0, 1].set_xlabel("faze")
    ax[0, 1].set_ylim(1 - 1.6 * hl, 1 + 0.6 * hl)
    fh = ((t - t0 - 0.5 * P + 0.5 * P) % P) - 0.5 * P
    m = np.abs(fh) < okno / 24
    ax[1, 0].plot(fh[m] * 24, f[m], ".", ms=1, color="0.6")
    x, y = binuj(fh[m] * 24, f[m], np.linspace(-okno, okno, 80))
    ax[1, 0].plot(x, y, color="C3", lw=2)
    ax[1, 0].set_title(f"Pulka obehu: {ph[0]*100:.3f} %")
    ax[1, 0].set_xlabel("hodiny od faze 0.5")
    ax[1, 1].plot(v.period, v.power, lw=0.6)
    ax[1, 1].set_xscale("log")
    ax[1, 1].axvline(P, color="C3", alpha=0.3, lw=4)
    ax[1, 1].set_title("Hledani periody")
    fig.suptitle(f"TIC {tic}")
    fig.tight_layout()
    fig.savefig(zaklad + ".png", dpi=90)
    plt.close(fig)
    out.close()
