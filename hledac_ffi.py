"""
Hledac OSAMOCENYCH prechodu v datech ze sirokouhlych snimku TESSu (FFI).

Planety s dlouhou dobou obehu (desitky az stovky dni) prejdou pred hvezdou
v datech TESSu treba jen jednou nebo dvakrat. Automaticke hledani NASA
potrebuje aspon 2-3 pravidelne prechody, takze tyhle planety casto prehledne.
Tento skript hleda jednotlive poklesy jasu, i kdyz se neopakuji.

Pouziti:
    python hledac_ffi.py --seznam hvezdy_ffi.txt [--dil 0 --dilu 6] [--vlozit]
    python hledac_ffi.py --demo
--vlozit  do kazde hvezdy vlozi umely prechod (kontrola, ze ho skript najde)
"""
import argparse
import json
import os
import signal
import socket
import time
import warnings

socket.setdefaulttimeout(60)            # zadne spojeni nesmi viset dele nez minutu

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

SLOZKA = "vysledky_ffi"
DELKY_H = [2, 3, 4.5, 6.5, 9, 13]      # zkousene delky prechodu v hodinach
PRAH_ZAPIS = 6.0                         # udalosti nad timto SNR se zapisuji (pro kontrolu mezi hvezdami)
PRAH_KANDIDAT = 7.5                      # od tohoto SNR je udalost zajimava
UMELY = dict(hloubka=0.004, delka_h=6.0)  # umely prechod pro --vlozit


# ---------------------------------------------------------------- data
def stahni(tic):
    import lightkurve as lk
    sr = lk.search_lightcurve(f"TIC {tic}", mission="TESS")
    if len(sr) == 0:
        return None, "zadna data"
    autori = np.array([str(a) for a in sr.table["author"]])
    exp = np.array([float(getattr(e, "value", e)) for e in sr.table["exptime"]])
    if np.any((autori == "SPOC") & (exp <= 120)):
        return None, "ma 2min data (prohledano NASA)"
    vysledek = []
    for autor in ("QLP", "TESS-SPOC"):
        sel = sr[autori == autor]
        if len(sel) > 0:
            sektory = np.array(sel.table["sequence_number"])
            _, prvni = np.unique(sektory, return_index=True)   # jeden soubor na sektor
            sel = sel[np.sort(prvni)]
            for i in range(len(sel)):
                try:
                    if autor == "QLP":
                        try:
                            lc = sel[i].download(quality_bitmask="hardest", flux_column="kspsap_flux")
                        except Exception:
                            lc = sel[i].download(quality_bitmask="hardest")
                    else:
                        lc = sel[i].download(quality_bitmask="hard")
                    if lc is not None:
                        vysledek.append(lc)
                except Exception as e:
                    print(f"    sektor {sektory[i]}: {e}")
            if vysledek:
                return (vysledek, autor), ""
    return None, "zadna FFI data (QLP ani TESS-SPOC)"


def priprav(lcs):
    """Spoji sektory, vyrovna pomale zmeny jasu, vrati cas, surovy a vyrovnany tok, cislo sektoru."""
    from wotan import flatten
    T, F, S = [], [], []
    for lc in lcs:
        lc = lc.remove_nans().normalize()
        t, f = np.asarray(lc.time.value, float), np.asarray(lc.flux.value, float)
        ok = np.isfinite(t) & np.isfinite(f)
        T.append(t[ok]), F.append(f[ok]), S.append(np.full(ok.sum(), int(lc.meta.get("SECTOR", 0))))
    t, f, s = np.concatenate(T), np.concatenate(F), np.concatenate(S)
    poradi = np.argsort(t)
    t, f, s = t[poradi], f[poradi], s[poradi]
    return t, f, s


def vyrovnej(t, f, s):
    from wotan import flatten
    ploche, trend = flatten(t, f, method="biweight", window_length=2.5, edge_cutoff=0.5,
                            break_tolerance=0.2, return_trend=True)
    ok = np.isfinite(ploche)
    # odstrani jednotlive body nahoru (kosmicke paprsky apod.)
    mad = 1.4826 * np.nanmedian(np.abs(ploche[ok] - np.nanmedian(ploche[ok])))
    ok &= ploche < 1 + 5 * mad
    # useky po 0.5 dne s vyrazne vetsim rozptylem nez obvykle (rozptylene svetlo apod.) zahodit
    biny = np.floor((t - t[0]) / 0.5).astype(int)
    rozptyl = np.full(biny.max() + 1, np.nan)
    for b in np.unique(biny[ok]):
        m = ok & (biny == b)
        if m.sum() >= 5:
            # rozptyl ze sousednich bodu: pomaly pokles (prechod) ho nezvetsi, rychly sum ano
            dif = np.diff(ploche[m])
            rozptyl[b] = 1.4826 * np.median(np.abs(dif - np.median(dif))) / np.sqrt(2)
    # "normalni" rozptyl zvlast pro kazdy sektor (ruzne kadence = ruzny sum na bod)
    typicky = np.full(rozptyl.size, np.nan)
    for sek in np.unique(s):
        b_sek = np.unique(biny[s == sek])
        typicky[b_sek] = np.nanmedian(rozptyl[b_sek])
    spatne = (rozptyl > 2.0 * typicky) | np.isnan(rozptyl)
    # zahodit i pul dne pred a po spatnem useku (nabehy a dobehy)
    spatne_roz = spatne.copy()
    spatne_roz[1:] |= spatne[:-1]
    spatne_roz[:-1] |= spatne[1:]
    ok &= ~spatne_roz[biny]
    return ok, ploche, trend


# ---------------------------------------------------------------- hledani
def hledej_udalosti(t, f, s):
    """Pro kazdou delku prechodu posouva 'okenko' po datech a hleda misto, kde je jas nizsi."""
    # interval mezi snimky se v ruznych letech lisi (30 min, 10 min, 200 s) -> zvlast pro kazdy sektor
    kad_sektoru = {}
    for sek in np.unique(s):
        tt = t[s == sek]
        kad_sektoru[sek] = np.median(np.diff(tt)) if tt.size > 2 else np.nan
    csum = np.r_[0, np.cumsum(f - 1)]
    udalosti = []
    for D in DELKY_H:
        d = D / 24
        # sum na teto casove skale zvlast pro kazdy sektor (zahrnuje i "cerveny" sum)
        sum_sektor = {}
        for sek in np.unique(s):
            m = s == sek
            tt, ff = t[m], f[m]
            biny = np.floor((tt - tt[0]) / d)
            _, inv, pocty = np.unique(biny, return_inverse=True, return_counts=True)
            prumery = np.bincount(inv, weights=ff) / pocty
            plne = pocty >= 0.6 * d / kad_sektoru[sek]
            if plne.sum() > 10:
                stred = np.median(prumery[plne])
                sum_sektor[sek] = 1.4826 * np.median(np.abs(prumery[plne] - stred))
        stredy = np.arange(t[0] + d, t[-1] - d, min(d / 6, 0.05))
        a = np.searchsorted(t, stredy - d / 2)
        b = np.searchsorted(t, stredy + d / 2)
        n = b - a
        sek_stredu = s[np.clip(a, 0, t.size - 1)]
        ocekavano = d / np.array([kad_sektoru[k] for k in sek_stredu])
        dost = n >= np.maximum(4, 0.7 * ocekavano)
        # data musi byt i kolem prechodu (ne na kraji mezery)
        okraj = np.maximum(d, 0.25)
        pred = np.searchsorted(t, stredy - d / 2 - okraj)
        po = np.searchsorted(t, stredy + d / 2 + okraj)
        dost &= (a - pred >= 0.7 * okraj / d * ocekavano) & (po - b >= 0.7 * okraj / d * ocekavano)
        prumer = np.full(stredy.size, np.nan)
        prumer[dost] = (csum[b[dost]] - csum[a[dost]]) / n[dost]
        hloubka = -prumer
        sigma = np.array([sum_sektor.get(k, np.nan) for k in sek_stredu])
        snr = hloubka / sigma
        snr[~dost] = np.nan
        for i in np.where(snr > PRAH_ZAPIS)[0]:
            udalosti.append(dict(cas=float(stredy[i]), delka_h=D, hloubka=float(hloubka[i]),
                                 snr=float(snr[i]), sektor=int(sek_stredu[i]),
                                 bodu=int(n[i])))
    # sloucit prekryvajici se: ze skupiny skoro stejne silnych vybrat tu nejhlubsi
    # (okno, ktere prechod pokryva presne, ne prilis dlouhe okno)
    udalosti.sort(key=lambda u: -u["snr"])
    pouzite = np.zeros(len(udalosti), bool)
    casy_u = np.array([u["cas"] for u in udalosti])
    delky_u = np.array([u["delka_h"] for u in udalosti]) / 24
    vybrane = []
    for i, u in enumerate(udalosti):
        if pouzite[i]:
            continue
        skupina = np.where(~pouzite & (np.abs(casy_u - u["cas"]) < np.maximum(delky_u, delky_u[i])))[0]
        silne = [j for j in skupina if udalosti[j]["snr"] >= 0.85 * u["snr"]]
        nej = max(silne, key=lambda j: udalosti[j]["hloubka"])
        vybrane.append(udalosti[nej])
        pouzite[skupina] = True
    return vybrane[:40]


def zkontroluj(u, t, f):
    """Jednoduche kontroly tvaru: neni to jeden ulet? je to pokles s okraji? je okoli klidne?"""
    d = u["delka_h"] / 24
    v = np.abs(t - u["cas"]) < d / 2
    if v.sum() < 4:
        return "malo bodu"
    mezery = np.where(np.diff(t) > 0.15)[0]
    konce_mezer, zacatky_mezer = t[mezery + 1], t[mezery]
    zacatek, konec = u["cas"] - d / 2, u["cas"] + d / 2
    if np.any((zacatek - konce_mezer >= -d) & (zacatek - konce_mezer < 0.6)):
        return "hned po mezere v datech (nabeh dalekohledu)"
    if np.any((zacatky_mezer - konec >= -d) & (zacatky_mezer - konec < 0.3)):
        return "tesne pred mezerou v datech"
    # sum v okoli +-2.5 dne na stejne casove skale
    okoli = (np.abs(t - u["cas"]) < 2.5) & ~(np.abs(t - u["cas"]) < d)
    if okoli.sum() > 20:
        tt, ff = t[okoli], f[okoli]
        biny = np.floor((tt - tt[0]) / d)
        _, inv, pocty = np.unique(biny, return_inverse=True, return_counts=True)
        prum = (np.bincount(inv, weights=ff) / pocty)[pocty >= 3]
        if prum.size >= 6:
            lok_sigma = 1.4826 * np.median(np.abs(prum - np.median(prum)))
            u["snr_lokalni"] = float(u["hloubka"] / lok_sigma) if lok_sigma > 0 else 0.0
            podobne = np.sum(1 - prum > 0.5 * u["hloubka"])
            if u["snr_lokalni"] < 6:
                return "v okoli je velky sum"
            if podobne >= 2:
                return "v okoli jsou dalsi podobne poklesy (hlucny usek)"
    ff = np.sort(f[v])
    bez_nejhorsich = ff[max(1, v.sum() // 10):]            # vyhod 10 % nejnizsich bodu
    if 1 - bez_nejhorsich.mean() < 0.5 * u["hloubka"]:
        return "par uletlych bodu"
    # ramp: prvni a druha polovina by mely byt podobne hluboke
    pul1 = f[v & (t < u["cas"])]
    pul2 = f[v & (t >= u["cas"])]
    if len(pul1) > 2 and len(pul2) > 2:
        h1, h2 = 1 - pul1.mean(), 1 - pul2.mean()
        if min(h1, h2) < 0.25 * max(h1, h2):
            return "jen na jedne strane (schod v datech?)"
    if u["hloubka"] > 0.03:
        return "prilis hluboky (spis dvojhvezda)"
    return ""


def vloz_umely(t_dobre, f, rng, t):
    """Vlozi jeden umely prechod do nahodneho mista s dobrymi daty (kontrola citlivosti)."""
    kandidati = t_dobre[(t_dobre > t[0] + 2) & (t_dobre < t[-1] - 2)]
    tc = float(rng.choice(kandidati))
    d = UMELY["delka_h"] / 24
    faze = np.abs(t - tc) / (d / 2)
    tvar = np.clip(1 - faze, 0, None) ** 0.3 * (faze < 1)     # zaoblene okraje
    return f * (1 - UMELY["hloubka"] * tvar), tc


# ---------------------------------------------------------------- grafy
def nakresli(tic, t, surovy, trend, ploche, ok, udalosti, soubor, autor):
    ukaz = sorted([u for u in udalosti if u["snr"] >= PRAH_KANDIDAT],
                  key=lambda u: (bool(u.get("problem")), -u["snr"]))[:4]
    n = max(1, len(ukaz))
    fig = plt.figure(figsize=(14, 3.2 + 3.2 * ((n + 1) // 2)))
    ax0 = fig.add_subplot(1 + (n + 1) // 2, 1, 1)
    ax0.plot(t[ok], ploche[ok], ".", ms=0.5, color="0.6")
    for u in ukaz:
        ax0.axvline(u["cas"], color="C3", alpha=0.5, lw=2)
    ax0.set_title(f"TIC {tic} ({autor}): vyrovnany jas, cervene = podezrele poklesy")
    ax0.set_xlabel("cas [BTJD]")
    lo, hi = np.percentile(ploche[ok], [0.2, 99.8])
    ax0.set_ylim(lo - (hi - lo) * 0.3, hi + (hi - lo) * 0.1)
    for j, u in enumerate(ukaz):
        ax = fig.add_subplot(1 + (n + 1) // 2, 2, 3 + j)
        okno = np.abs(t - u["cas"]) < 1.5
        ax.plot((t[okno] - u["cas"]) * 24, surovy[okno] / np.nanmedian(trend[okno]) + 0.0,
                ".", ms=2, color="0.75", label="surova data")
        ax.plot((t[okno & ok] - u["cas"]) * 24, ploche[okno & ok], ".", ms=2, color="0.2",
                label="vyrovnana")
        tb, fb = (t[okno & ok] - u["cas"]) * 24, ploche[okno & ok]
        if tb.size > 10:
            hrany = np.arange(-36, 37, 1.0)
            idx = np.digitize(tb, hrany)
            ax.plot((hrany[1:] + hrany[:-1]) / 2,
                    [np.median(fb[idx == k]) if np.sum(idx == k) >= 2 else np.nan
                     for k in range(1, len(hrany))], color="C3", lw=1.8, label="prumer po hodinach")
        ax.axvspan(-u["delka_h"] / 2, u["delka_h"] / 2, color="C3", alpha=0.12)
        ax.set_title(f"t={u['cas']:.2f}  hloubka {u['hloubka']*100:.2f} %  delka {u['delka_h']} h  "
                     f"SNR {u['snr']:.1f}  {u.get('problem','')}", fontsize=9)
        ax.set_xlabel("hodiny")
        if j == 0:
            ax.legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    fig.savefig(soubor, dpi=90)
    plt.close(fig)


# ---------------------------------------------------------------- hlavni
def zpracuj(tic, vlozit=False, rng=None, demo_data=None):
    if demo_data is not None:
        t, f, s = demo_data
        autor = "simulace"
    else:
        data, chyba = stahni(tic)
        if data is None:
            return dict(tic=tic, chyba=chyba)
        lcs, autor = data
        t, f, s = priprav(lcs)
    umely = None
    if vlozit:
        ok0, _, _ = vyrovnej(t, f, s)
        f, umely = vloz_umely(t[ok0], f, rng, t)
    ok, ploche, trend = vyrovnej(t, f, s)
    udalosti = hledej_udalosti(t[ok], ploche[ok], s[ok])
    for u in udalosti:
        u["problem"] = zkontroluj(u, t[ok], ploche[ok])
    vysledek = dict(tic=tic, autor=autor, sektoru=int(len(np.unique(s))),
                    davka=os.environ.get("DAVKA", "rucne"),
                    dnu_dat=round(float(np.sum(np.minimum(np.diff(t), 0.05))), 1),
                    rozsah_dnu=round(float(t[-1] - t[0]), 1), udalosti=udalosti, chyba="")
    if umely is not None:
        nalez = [u for u in udalosti if abs(u["cas"] - umely) < 0.25]
        vysledek["umely_cas"] = umely
        v = np.abs(t - umely) < UMELY["delka_h"] / 48
        vysledek["umely_zbylo_bodu"] = f"{int((v & ok).sum())}/{int(v.sum())}"
        vysledek["umely_snr"] = max([u["snr"] for u in nalez], default=0)
        vysledek["umely_nalezen"] = any(u["snr"] >= PRAH_KANDIDAT and not u["problem"] for u in nalez)
    if any(u["snr"] >= PRAH_KANDIDAT and not u["problem"] for u in udalosti):
        nakresli(tic, t, f, trend, ploche, ok, udalosti,
                 os.path.join(SLOZKA, f"TIC_{tic}.png"), autor)
    return vysledek


def demo():
    rng = np.random.default_rng(3)
    T, F, S = [], [], []
    for k, start in enumerate([0, 28, 56, 84]):                 # 4 sektory po 27 dnech, 30 min
        t = np.arange(start, start + 27, 0.5 / 24)
        t = t[(t < start + 13) | (t > start + 14.2)]
        f = 1 + 0.002 * np.sin(t / 3.1) + rng.normal(0, 0.0012, t.size)
        T.append(t), F.append(f), S.append(np.full(t.size, k + 1))
    t, f, s = np.concatenate(T), np.concatenate(F), np.concatenate(S)
    # jeden skutecny 'osamoceny prechod' 0.25 %, 7 h, v case 66.3
    v = np.abs(t - 66.3) < 3.5 / 24
    f[v] *= 1 - 0.0025
    # schod na okraji mezery (falesny poplach, ktery ma skript ignorovat)
    f[(t > 14.2) & (t < 14.5)] -= 0.004
    return t, f, s


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--seznam")
    p.add_argument("--dil", type=int, default=0)
    p.add_argument("--dilu", type=int, default=1)
    p.add_argument("--vlozit", action="store_true")
    p.add_argument("--hloubka", type=float, default=UMELY["hloubka"])
    p.add_argument("--demo", action="store_true")
    a = p.parse_args()
    os.makedirs(SLOZKA, exist_ok=True)
    os.makedirs(os.path.join(SLOZKA, "json"), exist_ok=True)
    rng = np.random.default_rng(42)
    UMELY["hloubka"] = a.hloubka
    if a.demo:
        r = zpracuj("DEMO", demo_data=demo())
        for u in r["udalosti"][:5]:
            print(f"  t={u['cas']:.2f} D={u['delka_h']}h hloubka={u['hloubka']*100:.3f}% "
                  f"SNR={u['snr']:.1f} {u['problem']}")
        raise SystemExit
    with open(a.seznam, encoding="utf-8") as s:
        hvezdy = [r.split("#")[0].strip().replace("TIC", "").strip() for r in s
                  if r.split("#")[0].strip()]
    moje = hvezdy[a.dil::a.dilu]
    print(f"Dil {a.dil}/{a.dilu}: {len(moje)} hvezd")
    def limit(*_):
        raise TimeoutError("hvezda trvala dele nez 12 minut")
    signal.signal(signal.SIGALRM, limit)
    try:
        from astropy.utils.data import conf
        conf.remote_timeout = 60
    except Exception:
        pass
    for tic in moje:
        start = time.time()
        signal.alarm(720)
        try:
            r = zpracuj(tic, a.vlozit, rng)
        except Exception as e:
            r = dict(tic=tic, chyba=f"{type(e).__name__}: {e}"[:200])
        finally:
            signal.alarm(0)
        r.setdefault("davka", os.environ.get("DAVKA", "rucne"))
        silne = [u for u in r.get("udalosti", []) if u["snr"] >= PRAH_KANDIDAT]
        print(f"  TIC {tic}: {r.get('sektoru','-')} sektoru, {len(silne)} silnych udalosti "
              f"{r.get('chyba','')} {'umely: SNR %.1f %s' % (r.get('umely_snr', 0), 'NALEZEN' if r.get('umely_nalezen') else 'nenalezen') if 'umely_cas' in r else ''} "
              f"({time.time() - start:.0f} s)", flush=True)
        with open(os.path.join(SLOZKA, "json", f"TIC_{tic}.json"), "w") as s:
            json.dump(r, s)
