"""
Analisis kurva cahaya TESS sektor 2 untuk WASP-18 b (TIC 100100827).
Langkah: seleksi data -> BLS (periode awal) -> detrending lokal per transit ->
pencocokan model (batman, setara dengan model integral) -> MCMC (emcee) ->
besaran turunan -> pengecekan dengan model integral -> gambar.
"""
import json
import numpy as np
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from scipy.optimize import minimize
import batman, emcee
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from verifikasi_model import penurunan_fluks

rng = np.random.default_rng(42)

# ---------- 1. Data ----------
h = fits.open("data/wasp18_s02_lc.fits")
d = h[1].data
t, f, e, q = d["TIME"], d["PDCSAP_FLUX"], d["PDCSAP_FLUX_ERR"], d["QUALITY"]
m = (q == 0) & np.isfinite(t) & np.isfinite(f) & np.isfinite(e)
t, f, e = t[m].astype(float), f[m].astype(float), e[m].astype(float)
med = np.median(f); f, e = f / med, e / med
print(f"Titik data terpakai: {len(t)}, rentang {t.max()-t.min():.2f} hari (BTJD {t.min():.2f} - {t.max():.2f})")

# ---------- 2. BLS ----------
bls = BoxLeastSquares(t, f, e)
periods = np.linspace(0.5, 3.0, 20000)
res = bls.power(periods, 0.08)
i = np.argmax(res.power)
P0, T00, dur0, dep0 = res.period[i], res.transit_time[i], res.duration[i], res.depth[i]
print(f"BLS: P = {P0:.5f} d, T0 = {T00:.4f}, kedalaman kotak = {dep0*1e6:.0f} ppm")

# ---------- 3. Detrending lokal per transit ----------
n_ep = np.round((t - T00) / P0)
dt = t - (T00 + n_ep * P0)
win, inner = 0.20, 0.065          # hari: jendela total dan batas dalam (di luar transit)
keep = np.abs(dt) < win
tt, ff, ee, nn = [], [], [], []
n_used = 0
for k in np.unique(n_ep[keep]):
    s = keep & (n_ep == k)
    oot = s & (np.abs(dt) > inner)
    intr = s & (np.abs(dt) <= inner)
    if oot.sum() < 60 or intr.sum() < 40:      # butuh dua sisi dan inti transit
        continue
    if (dt[oot] < 0).sum() < 25 or (dt[oot] > 0).sum() < 25:
        continue
    c = np.polyfit(dt[oot], f[oot], 2)   # baseline kuadratik: menyerap lengkung kurva fase
    base = np.polyval(c, dt[s])
    tt.append(t[s]); ff.append(f[s] / base); ee.append(e[s] / base)
    n_used += 1
tt, ff, ee = map(np.concatenate, (tt, ff, ee))
print(f"Transit lengkap yang dipakai: {n_used}, titik di jendela: {len(tt)}")

# ---------- 4. Model ----------
prm = batman.TransitParams()
prm.t0, prm.per, prm.rp, prm.a, prm.inc = 0.0, P0, 0.1, 3.5, 85.0
prm.ecc, prm.w, prm.limb_dark, prm.u = 0.0, 90.0, "quadratic", [0.3, 0.2]
# t0 referensi: transit di tengah data supaya T0 dan P tidak berkorelasi kuat
Nmid = np.round((np.median(tt) - T00) / P0)
Tref = T00 + Nmid * P0
model = batman.TransitModel(prm, tt - Tref, supersample_factor=5, exp_time=2/1440)

names = ["dT0", "P", "p", "aR", "b", "q1", "q2", "lnsig"]

def unpack(th):
    dT0, P, p, aR, b, q1, q2, lnsig = th
    u1 = 2 * np.sqrt(q1) * q2
    u2 = np.sqrt(q1) * (1 - 2 * q2)
    inc = np.degrees(np.arccos(b / aR))
    return dT0, P, p, aR, b, u1, u2, inc, np.exp(lnsig)

def lc(th, tm=None):
    dT0, P, p, aR, b, u1, u2, inc, _ = unpack(th)
    prm.t0, prm.per, prm.rp, prm.a, prm.inc, prm.u = dT0, P, p, aR, inc, [u1, u2]
    if tm is None:
        return model.light_curve(prm)
    return batman.TransitModel(prm, tm, supersample_factor=5, exp_time=2/1440).light_curve(prm)

def lnprob(th):
    dT0, P, p, aR, b, q1, q2, lnsig = th
    if not (-0.02 < dT0 < 0.02 and 0.9 * P0 < P < 1.1 * P0 and 0.01 < p < 0.3
            and 1.5 < aR < 10 and 0 <= b < 1 and 0 < q1 < 1 and 0 < q2 < 1 and -12 < lnsig < -3):
        return -np.inf
    r = ff - lc(th)
    s2 = np.exp(2 * lnsig)
    return -0.5 * np.sum(r**2 / s2 + np.log(2 * np.pi * s2))

th0 = np.array([0.0, P0, np.sqrt(dep0), 3.5, 0.3, 0.3, 0.3, np.log(np.std(ff))])
opt = minimize(lambda x: -lnprob(x), th0, method="Nelder-Mead",
               options={"maxiter": 20000, "maxfev": 20000, "xatol": 1e-9, "fatol": 1e-9})
opt = minimize(lambda x: -lnprob(x), opt.x, method="Nelder-Mead",
               options={"maxiter": 20000, "maxfev": 20000, "xatol": 1e-10, "fatol": 1e-10})
print("Optimum:", dict(zip(names, np.round(opt.x, 6))))

ndim, nw = len(th0), 40
p0 = opt.x + 1e-5 * rng.standard_normal((nw, ndim)) * np.abs(opt.x + 1e-3)
p0[:, 4] = np.clip(p0[:, 4], 0.0, 0.99)
sampler = emcee.EnsembleSampler(nw, ndim, lnprob)
sampler.run_mcmc(p0, 12000, progress=False)
try:
    tau = sampler.get_autocorr_time(discard=3000, quiet=True)
    print("Waktu autokorelasi:", np.round(tau, 1))
except Exception as ex:
    print("autocorr:", ex)
print("Fraksi penerimaan rata-rata:", np.mean(sampler.acceptance_fraction).round(3))
ch = sampler.get_chain(discard=3000, thin=15, flat=True)

# ---------- 5. Besaran turunan ----------
G = 6.67430e-11
dT0, P, p, aR, b = ch[:, 0], ch[:, 1], ch[:, 2], ch[:, 3], ch[:, 4]
q1, q2 = ch[:, 5], ch[:, 6]
u1 = 2 * np.sqrt(q1) * q2; u2 = np.sqrt(q1) * (1 - 2 * q2)
inc = np.degrees(np.arccos(b / aR))
Psec = P * 86400
rho = 3 * np.pi * aR**3 / (G * Psec**2)
T14 = P / np.pi * np.arcsin(np.sqrt((1 + p)**2 - b**2) / (aR * np.sin(np.radians(inc)))) * 24
T0 = Tref + dT0 + 2457000.0           # BJD_TDB
sig = np.exp(ch[:, 7])

def s(x, nd=5):
    lo, mid, hi = np.percentile(x, [16, 50, 84])
    return {"median": float(mid), "minus": float(mid - lo), "plus": float(hi - mid)}

hasil = {
    "T0_BJD_TDB": s(T0), "P_day": s(P), "Rp_Rs": s(p), "a_Rs": s(aR), "b": s(b),
    "inc_deg": s(inc), "u1": s(u1), "u2": s(u2), "rho_star_kg_m3": s(rho),
    "T14_hour": s(T14), "depth_p2_ppm": s(p**2 * 1e6), "scatter_ppm": s(sig * 1e6),
    "n_transits": n_used, "n_points": int(len(tt)), "Tref_BTJD": float(Tref),
}
json.dump(hasil, open("hasil_wasp18.json", "w"), indent=1)
for k, v in hasil.items():
    if isinstance(v, dict):
        print(f"{k:16s} = {v['median']:.6f} +{v['plus']:.6f} -{v['minus']:.6f}")

# ---------- 6. Pengecekan dengan model integral sendiri ----------
best = np.median(ch, axis=0)
dT0b, Pb, pb, aRb, bb, u1b, u2b, incb, _ = unpack(best)
ph = ((tt - Tref - dT0b + 0.5 * Pb) % Pb) - 0.5 * Pb
grid = np.linspace(-0.07, 0.07, 141)
zg = aRb * np.sqrt(np.sin(2*np.pi*grid/Pb)**2 + (np.cos(np.radians(incb))*np.cos(2*np.pi*grid/Pb))**2)
f_int = np.array([1 - penurunan_fluks(pb, z, u1b, u2b) for z in zg])
prm.t0, prm.per, prm.rp, prm.a, prm.inc, prm.u = 0.0, Pb, pb, aRb, incb, [u1b, u2b]
f_bat = batman.TransitModel(prm, grid).light_curve(prm)
print(f"Model integral vs batman pada parameter terbaik: selisih maks = {np.max(np.abs(f_int-f_bat))*1e6:.3f} ppm")
naive_p = np.sqrt(1 - f_int.min())
print(f"Kedalaman di pusat (model integral) = {(1-f_int.min())*1e6:.0f} ppm; "
      f"sqrt(kedalaman) = {naive_p:.4f} vs Rp/R* = {pb:.4f} ({(naive_p/pb-1)*100:.1f}% lebih besar)")

# ---------- 7. Gambar ----------
resid = ff - lc(best)
binw = 5 / 1440
bins = np.arange(-0.20, 0.20 + binw, binw)
idx = np.digitize(ph, bins)
bx = np.array([ph[idx == j].mean() for j in range(1, len(bins)) if (idx == j).sum() > 5])
by = np.array([ff[idx == j].mean() for j in range(1, len(bins)) if (idx == j).sum() > 5])
br = np.array([resid[idx == j].mean() for j in range(1, len(bins)) if (idx == j).sum() > 5])
gfine = np.linspace(-0.20, 0.20, 800)
prm.t0 = 0.0
mf = batman.TransitModel(prm, gfine, supersample_factor=5, exp_time=2/1440).light_curve(prm)

fig, ax = plt.subplots(2, 1, figsize=(6.5, 5.2), sharex=True,
                       gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05})
ax[0].plot(ph * 24, ff, ".", ms=1.5, color="0.75", rasterized=True, label="TESS 2-min data")
ax[0].plot(bx * 24, by, "o", ms=3.5, color="k", label="5-min bins")
ax[0].plot(gfine * 24, mf, "-", color="C3", lw=1.6, label="Best-fit integral model")
ax[0].set_ylabel("Normalised flux")
ax[0].legend(loc="lower right", fontsize=8, frameon=False)
ax[0].set_title("WASP-18 b, TESS Sector 2", fontsize=10)
ax[1].plot(ph * 24, resid * 1e3, ".", ms=1.5, color="0.75", rasterized=True)
ax[1].plot(bx * 24, br * 1e3, "o", ms=3.5, color="k")
ax[1].axhline(0, color="C3", lw=1)
ax[1].set_ylabel("Residual (ppt)")
ax[1].set_xlabel("Time from mid-transit (hours)")
ax[1].set_xlim(-4.8, 4.8)
fig.savefig("gambar_wasp18.png", dpi=300, bbox_inches="tight")
print("Gambar disimpan: gambar_wasp18.png")
