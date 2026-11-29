"""
Verifikasi model transit berbasis integral (draf Metode, naskah JPPPF).
Satuan panjang: jari-jari bintang R* = 1.
p = Rp/R*, z = jarak pusat planet ke pusat bintang (proyeksi langit).

Bentuk integral tunggal (dipakai untuk cakram seragam dan penggelapan tepi):
    dF(z) = [ int_0^1 I(r) * 2 r theta(r) dr ] / [ int_0^1 I(r) * 2 pi r dr ]
dengan 2*theta(r) = panjang sudut busur lingkaran berjari-jari r yang tertutup planet:
    theta(r) = pi                                 jika r <= p - z   (busur seluruhnya tertutup)
    theta(r) = arccos((r^2 + z^2 - p^2)/(2 r z))  jika |z - p| < r < z + p
    theta(r) = 0                                  selain itu
"""
import numpy as np
import sympy as sp
from scipy.integrate import quad
import batman

# ---------- 1. Luas irisan dua lingkaran: bentuk tertutup ----------
def luas_irisan(p, z):
    if z >= 1 + p:
        return 0.0
    if z <= 1 - p:
        return np.pi * p**2
    if z <= p - 1:          # planet lebih besar dari bintang (tidak dipakai)
        return np.pi
    k0 = np.arccos((p**2 + z**2 - 1) / (2 * p * z))
    k1 = np.arccos((1 - p**2 + z**2) / (2 * z))
    return p**2 * k0 + k1 - 0.5 * np.sqrt(max(4 * z**2 - (1 + z**2 - p**2)**2, 0.0))

# ---------- 2. Bentuk integral (polar, berpusat di bintang) ----------
def theta(r, p, z):
    if z == 0:
        return np.pi if r < p else 0.0
    if r <= p - z:
        return np.pi
    if abs(z - p) < r < z + p:
        c = (r**2 + z**2 - p**2) / (2 * r * z)
        return np.arccos(np.clip(c, -1, 1))
    return 0.0

def intensitas(r, u1, u2):
    mu = np.sqrt(max(1 - r**2, 0.0))
    return 1 - u1 * (1 - mu) - u2 * (1 - mu)**2

def penurunan_fluks(p, z, u1=0.0, u2=0.0):
    titik = sorted({x for x in (abs(z - p), z + p, 1.0) if 0 < x < 1})
    num, _ = quad(lambda r: intensitas(r, u1, u2) * 2 * r * theta(r, p, z),
                  0, 1, points=titik or None, limit=400, epsabs=1e-12, epsrel=1e-10)
    F0 = np.pi * (1 - u1 / 3 - u2 / 6)
    return num / F0

# ---------- Uji A: irisan seragam, integral vs bentuk tertutup ----------
print("UJI A  cakram seragam: integral 2r*theta(r) vs rumus tertutup")
p = 0.1
maxerr = 0
for z in np.linspace(0, 1.15, 47):
    a = luas_irisan(p, z) / np.pi
    b = penurunan_fluks(p, z)
    maxerr = max(maxerr, abs(a - b))
print(f"  galat maksimum = {maxerr:.2e}")

# ---------- Uji B: normalisasi fluks bintang (simbolik) ----------
r, u1s, u2s = sp.symbols('r u1 u2', positive=True)
mu = sp.sqrt(1 - r**2)
I = 1 - u1s * (1 - mu) - u2s * (1 - mu)**2
F0 = sp.simplify(sp.integrate(I * 2 * sp.pi * r, (r, 0, 1)))
print("\nUJI B  F0 = integral I(r) 2 pi r dr =", sp.factor(F0))

# ---------- Uji C: model integral vs batman (kode rujukan) ----------
print("\nUJI C  kurva cahaya model integral vs batman")
P, aR, inc, pp, u = 1.0, 3.5, 85.0, 0.1, [0.4, 0.2]
prm = batman.TransitParams()
prm.t0, prm.per, prm.rp, prm.a, prm.inc = 0.0, P, pp, aR, inc
prm.ecc, prm.w, prm.limb_dark, prm.u = 0.0, 90.0, "quadratic", u
t = np.linspace(-0.08, 0.08, 161)
f_bat = batman.TransitModel(prm, t).light_curve(prm)

def z_dari_t(t, P, aR, inc):
    ph = 2 * np.pi * t / P
    return aR * np.sqrt(np.sin(ph)**2 + (np.cos(np.radians(inc)) * np.cos(ph))**2)

f_int = np.array([1 - penurunan_fluks(pp, z, *u) for z in z_dari_t(t, P, aR, inc)])
print(f"  galat maksimum = {np.max(np.abs(f_int - f_bat))*1e6:.2f} ppm")

# ---------- Uji D: kedalaman transit tidak sama dengan p^2 ----------
print("\nUJI D  kedalaman di pusat (z = 0), p = 0.1")
for (a1, a2) in [(0, 0), (0.4, 0.2), (0.6, 0.1)]:
    d = penurunan_fluks(0.1, 0.0, a1, a2)
    aprox = 0.01 / (1 - a1 / 3 - a2 / 6)
    print(f"  u=({a1},{a2}): integral = {d:.6f}, aproksimasi p^2/(1-u1/3-u2/6) = {aprox:.6f}")

# ---------- Uji E: kerapatan bintang dari hukum Kepler III ----------
G = 6.674e-11
Msun, Rsun = 1.989e30, 6.957e8
Pday = 1.0
aR_sun = (G * Msun * (Pday * 86400)**2 / (4 * np.pi**2))**(1/3) / Rsun
rho = 3 * np.pi * aR_sun**3 / (G * (Pday * 86400)**2)
rho_sun = Msun / (4/3 * np.pi * Rsun**3)
print("\nUJI E  bintang mirip Matahari, P = 1 hari")
print(f"  a/R* = {aR_sun:.3f};  rho* dari (a/R*, P) = {rho:.1f} kg/m^3;  rho_matahari = {rho_sun:.1f} kg/m^3")
