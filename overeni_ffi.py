"""
Podrobne overeni osamoceneho poklesu z FFI dat.

Pouziti: python overeni_ffi.py TIC CAS_BTJD DELKA_HODIN SEKTOR [OCEKAVANA_HLOUBKA_%]
  CAS_BTJD = auto -> najde nejvyraznejsi pravidelny prechod v sektoru sam (kontrola na znamych planetach)
Vystup: vysledky_ffi/overeni/TIC_<tic>.txt a .png
  1. co o hvezde vi ExoFOP (TOI, CTOI, poznamky)
  2. sousedni hvezdy z Gaia do 2 arcmin
  3. pixely snimku (TESScut): rozdilovy obrazek "pred - behem" poklesu
     -> kde na obloze ubylo svetlo? na nasi hvezde, nebo vedle?
  4. svetelne krivky jednotlivych pixelu kolem hvezdy
  5. nezavisle zpracovani NASA (TESS-SPOC), pokud existuje
"""
import json
import os
import sys
import urllib.request
import warnings

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
tic, sektor = sys.argv[1], int(sys.argv[4])
tc = None if sys.argv[2] == "auto" else float(sys.argv[2])
delka_h = float(sys.argv[3])
ocekavano = float(sys.argv[5]) if len(sys.argv) > 5 else None
verdikt = dict(tic=tic, cas=tc, sektor=sektor, na_hvezde=False, verdikt="kontrola neprobehla")
os.makedirs("vysledky_ffi/overeni", exist_ok=True)
zaklad = f"vysledky_ffi/overeni/TIC_{tic}_s{sektor}"
vystup = open(zaklad + ".txt", "w", encoding="utf-8")


def pis(*a):
    text = " ".join(str(x) for x in a)
    print(text, flush=True)
    vystup.write(text + "\n")


def stahni(url):
    req = urllib.request.Request(url, headers={"User-Agent": "hledani-planet"})
    return urllib.request.urlopen(req, timeout=120).read().decode("utf-8", "replace")


pis(f"=== Overeni TIC {tic}: pokles v case {tc} BTJD, delka ~{delka_h} h, sektor {sektor} ===\n")

# 1) ExoFOP
pis("--- ExoFOP ---")
ra = dec = None
try:
    d = json.loads(stahni(f"https://exofop.ipac.caltech.edu/tess/target.php?id={tic}&json"))
    for k, v in d.items():
        pis(f"  {k}:", json.dumps(v, ensure_ascii=False)[:500])
    zakl = d.get("basic_info", {})
    ra, dec = float(zakl.get("ra")), float(zakl.get("dec"))
except Exception as e:
    pis("ExoFOP chyba:", e)
if ra is None:
    from astroquery.mast import Catalogs
    t = Catalogs.query_criteria(catalog="Tic", ID=int(tic))
    ra, dec = float(t["ra"][0]), float(t["dec"][0])
    pis("TIC:", {c: str(t[c][0]) for c in ("Tmag", "Teff", "rad", "mass", "d", "contratio", "lumclass")})
pis("RA/Dec:", ra, dec)

# 2) Gaia sousedi
pis("\n--- Gaia: hvezdy do 120\" ---")
sousedi = []
try:
    from astroquery.gaia import Gaia
    q = f"""SELECT source_id, ra, dec, phot_g_mean_mag, ruwe,
            DISTANCE(POINT(ra,dec), POINT({ra},{dec}))*3600 AS sep
            FROM gaiadr3.gaia_source
            WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({ra},{dec},{120/3600}))
            AND phot_g_mean_mag < 19 ORDER BY sep"""
    tab = Gaia.launch_job(q).get_results()
    g0 = float(tab["phot_g_mean_mag"][0])
    for r in tab:
        dg = float(r["phot_g_mean_mag"]) - g0
        potreba = 0.0077 * 10 ** (0.4 * dg) * 100
        sousedi.append((float(r["ra"]), float(r["dec"]), float(r["phot_g_mean_mag"])))
        pis(f"   G={float(r['phot_g_mean_mag']):.2f}  vzdalenost={float(r['sep']):5.1f}\"  "
            f"rozdil={dg:+.2f} mag  RUWE={float(r['ruwe']):.2f}  "
            f"-> aby zpusobila pokles, musela by zeslabnout o {potreba:.0f} %")
except Exception as e:
    pis("Gaia chyba:", e)

# 3+4) TESScut pixely
pis("\n--- Pixely snimku (TESScut) ---")
import lightkurve as lk
fig = plt.figure(figsize=(16, 10))
try:
    sr = lk.search_tesscut(f"TIC {tic}", sector=sektor)
    tpf = sr.download(cutout_size=13, quality_bitmask="default")
    t = np.asarray(tpf.time.value, float)
    fl = np.asarray(tpf.flux.value, float)
    ok = np.all(np.isfinite(fl.reshape(len(t), -1)), axis=1) & np.isfinite(t)
    t, fl = t[ok], fl[ok]
    if tc is None:
        # automaticky: najit pravidelny prechod v jasu nejjasnejsich pixelu kolem hvezdy
        from astropy.timeseries import BoxLeastSquares
        hp = tpf.wcs.world_to_pixel_values(ra, dec)
        hx0, hy0 = int(round(float(hp[0]))), int(round(float(hp[1])))
        kr = fl[:, hy0 - 1:hy0 + 2, hx0 - 1:hx0 + 2].sum(axis=(1, 2))
        kr = kr / np.nanmedian(kr)
        from wotan import flatten
        kr = flatten(t, kr, method="biweight", window_length=1.0)
        m = np.isfinite(kr)
        v = BoxLeastSquares(t[m], kr[m]).autopower([0.06, 0.1, 0.15], minimum_period=1, maximum_period=10)
        i = int(np.argmax(v.power))
        P, t0 = float(v.period[i]), float(v.transit_time[i])
        tc = t0 + P * np.round((np.median(t) - t0) / P)
        delka_h = float(v.duration[i] * 24)
        ocekavano = float(v.depth[i] * 100)
        verdikt["cas"] = tc
        pis(f"Automaticky nalezeny prechod: perioda {P:.4f} d, cas {tc:.4f}, delka {delka_h:.2f} h, "
            f"hloubka {ocekavano:.3f} %")
    # odecet pozadi (median nejtmavsich pixelu v kazdem snimku)
    pozadi = np.nanpercentile(fl.reshape(len(t), -1), 20, axis=1)
    fl = fl - pozadi[:, None, None]
    d_in = delka_h / 24 / 2 * 0.8
    behem = np.abs(t - tc) < d_in
    okoli = (np.abs(t - tc) > 3 * d_in) & (np.abs(t - tc) < 3 * d_in + 0.5)
    pis(f"Snimku behem poklesu: {behem.sum()}, v okoli: {okoli.sum()}")
    obr_mimo = np.nanmedian(fl[okoli], axis=0)
    obr_behem = np.nanmedian(fl[behem], axis=0)
    rozdil = obr_mimo - obr_behem
    # chyba rozdilu z rozptylu v okoli
    chyba = np.nanstd(fl[okoli], axis=0) * np.sqrt(1 / behem.sum() + 1 / okoli.sum())
    vyznam = rozdil / chyba
    ny, nx = obr_mimo.shape
    cy, cx = np.unravel_index(np.nanargmax(obr_mimo), obr_mimo.shape)
    hvezda_px = tpf.wcs.world_to_pixel_values(ra, dec)
    pis(f"Hvezda na pixelu x={float(hvezda_px[0]):.2f}, y={float(hvezda_px[1]):.2f}; "
        f"nejjasnejsi pixel x={cx}, y={cy}")
    # tezisko rozdiloveho obrazku
    kladne = np.clip(rozdil, 0, None)
    yy, xx = np.mgrid[0:ny, 0:nx]
    okno = (np.abs(xx - float(hvezda_px[0])) <= 3) & (np.abs(yy - float(hvezda_px[1])) <= 3)
    w = kladne * okno
    if w.sum() > 0:
        tx, ty = (w * xx).sum() / w.sum(), (w * yy).sum() / w.sum()
        posun = np.hypot(tx - float(hvezda_px[0]), ty - float(hvezda_px[1])) * 21
        verdikt["posun_arcsec"] = round(float(posun), 1)
        pis(f"Tezisko ubytku svetla: x={tx:.2f}, y={ty:.2f} -> posun od hvezdy {posun:.1f}\" "
            f"(1 pixel = 21\")")
    pis(f"Nejvyznamnejsi pixel v rozdilu: {np.unravel_index(np.nanargmax(vyznam), vyznam.shape)[::-1]} "
        f"vyznam {np.nanmax(vyznam):.1f} sigma")
    # obrazky
    ax = fig.add_subplot(2, 3, 1)
    ax.imshow(obr_mimo, origin="lower", cmap="gray")
    ax.set_title("Snimek mimo pokles")
    ax2 = fig.add_subplot(2, 3, 2)
    im = ax2.imshow(vyznam, origin="lower", cmap="RdBu_r", vmin=-6, vmax=6)
    ax2.set_title("Kde ubylo svetlo (sigma)")
    plt.colorbar(im, ax=ax2, fraction=0.046)
    for a in (ax, ax2):
        a.plot(float(hvezda_px[0]), float(hvezda_px[1]), "x", color="lime", ms=12, mew=2)
        for sra, sdec, g in sousedi[1:15]:
            px = tpf.wcs.world_to_pixel_values(sra, sdec)
            if -0.5 < px[0] < nx - 0.5 and -0.5 < px[1] < ny - 0.5:
                a.plot(px[0], px[1], "o", mfc="none", color="orange", ms=max(3, 16 - g))
    # svetelna krivka apertury a mimo ni
    ap = obr_mimo > np.nanpercentile(obr_mimo, 90)
    from scipy import ndimage
    lab, _ = ndimage.label(ap)
    ap = lab == lab[int(round(float(hvezda_px[1]))), int(round(float(hvezda_px[0])))]
    krivka = fl[:, ap].sum(axis=1)
    okno_t = np.abs(t - tc) < 1.5
    ax3 = fig.add_subplot(2, 3, 3)
    norm = np.nanmedian(krivka[okno_t & ~behem])
    ax3.plot((t[okno_t] - tc) * 24, krivka[okno_t] / norm, ".", ms=2, color="0.3")
    ax3.axvspan(-delka_h / 2, delka_h / 2, color="C3", alpha=0.15)
    ax3.set_title(f"Vlastni apertura ({ap.sum()} px)")
    ax3.set_xlabel("hodiny")
    hl_ap = (1 - np.nanmedian(krivka[behem]) / np.nanmedian(krivka[okoli])) * 100
    pis(f"Hloubka ve vlastni aperture: {hl_ap:.2f} %")
    verdikt.update(hloubka_apertura=round(float(hl_ap), 4))
    # jednotlive pixely kolem hvezdy
    ax4 = fig.add_subplot(2, 3, (4, 5))
    hx, hy = int(round(float(hvezda_px[0]))), int(round(float(hvezda_px[1])))
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            px = fl[:, hy + dy, hx + dx]
            n = np.nanmedian(px[okno_t & ~behem])
            hl = (1 - np.nanmedian(px[behem]) / np.nanmedian(px[okoli])) * 100
            ax4.plot((t[okno_t] - tc) * 24 + (dx + 1) * 80, px[okno_t] / n - (dy + 1) * 0.05,
                     ".", ms=1)
            ax4.text((dx + 1) * 80 - 30, 1.01 - (dy + 1) * 0.05, f"{hl:.2f}%", fontsize=8)
            if dx == 0 and dy == 0:
                verdikt["hloubka_stred"] = round(float(hl), 4)
            pis(f"   pixel ({dx:+d},{dy:+d}): pokles {hl:.2f} %, podil svetla "
                f"{n / norm * 100:.0f} % apertury")
    ax4.set_title("Pixely 3x3 kolem hvezdy (stred = hvezda), cislo = hloubka poklesu v pixelu")
    ax4.set_yticks([])
except Exception as e:
    pis("TESScut chyba:", type(e).__name__, e)

# 5) nezavisle zpracovani TESS-SPOC
pis("\n--- Nezavisle zpracovani (TESS-SPOC) ---")
try:
    sr = lk.search_lightcurve(f"TIC {tic}", author="TESS-SPOC", sector=sektor)
    if len(sr) == 0:
        pis("TESS-SPOC pro tento sektor neexistuje")
    else:
        lc = sr[0].download(quality_bitmask="default").remove_nans().normalize()
        tt, ff = np.asarray(lc.time.value, float), np.asarray(lc.flux.value, float)
        b = np.abs(tt - tc) < d_in
        o = (np.abs(tt - tc) > 3 * d_in) & (np.abs(tt - tc) < 3 * d_in + 0.5)
        hl = (np.median(ff[o]) - np.median(ff[b])) * 100
        ch = np.std(ff[o]) / np.sqrt(max(b.sum(), 1)) * 100
        pis(f"TESS-SPOC hloubka: {hl:.3f} +- {ch:.3f} %  (bodu behem: {b.sum()})")
        ax5 = fig.add_subplot(2, 3, 6)
        w = np.abs(tt - tc) < 1.5
        ax5.plot((tt[w] - tc) * 24, ff[w], ".", ms=2, color="C0")
        ax5.axvspan(-delka_h / 2, delka_h / 2, color="C3", alpha=0.15)
        ax5.set_title(f"TESS-SPOC: {hl:.2f} %")
        ax5.set_xlabel("hodiny")
except Exception as e:
    pis("TESS-SPOC chyba:", e)

# --- strojovy verdikt ---
ap, st_, ps = verdikt.get("hloubka_apertura"), verdikt.get("hloubka_stred"), verdikt.get("posun_arcsec")
if ap is not None and st_ is not None:
    duvody = []
    if ocekavano and ap < 0.4 * ocekavano:
        duvody.append(f"v aperture jen {ap:.2f} % misto {ocekavano:.2f} %")
    if ap <= 0 or st_ < 0.6 * ap:
        duvody.append(f"v pixelu s hvezdou pokles {st_:.2f} % vs. apertura {ap:.2f} % (svetlo ubyva jinde)")
    if ps is not None and ps > 21:
        duvody.append(f"teziste ubytku {ps:.0f}\" od hvezdy")
    verdikt["na_hvezde"] = not duvody
    verdikt["verdikt"] = "pokles je na hvezde" if not duvody else "; ".join(duvody)
pis("\nVERDIKT:", verdikt["verdikt"])
with open(zaklad + ".json", "w") as s_:
    json.dump(verdikt, s_)
fig.suptitle(f"Overeni TIC {tic}, pokles t={tc}")
fig.tight_layout()
fig.savefig(zaklad + ".png", dpi=90)
pis("\nHotovo.")
vystup.close()
