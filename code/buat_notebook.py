"""Membuat notebook Tingkat 3 dalam dua versi: mahasiswa (berisi bagian kosong) dan dosen (lengkap)."""
import nbformat as nbf

# Setiap sel kode bisa memuat blok:  ### MULAI ISIAN ... ### SELESAI ISIAN
# Versi mahasiswa: isi blok diganti dengan petunjuk; versi dosen: blok dibiarkan.

cells = []
md = lambda s: cells.append(("md", s))
code = lambda s: cells.append(("code", s))

md("""# Integral di Balik Transit Eksoplanet: WASP-18 b dari Data TESS
**Mata kuliah:** Integral untuk Fisika (PFI071224), Program Studi Pendidikan Fisika, Universitas Sulawesi Barat
**Tingkat 3: Proyek Komputasi (Team-Based Project)**

Sub-CPMK yang dilatih:
- **Sub-CPMK 7:** merancang model teoritis yang berhubungan dengan konsep fisika menggunakan konsep integral.
- **Sub-CPMK 14:** mengomunikasikan hasil perancangan model teoritis dari konsep fisika menggunakan konsep integral.

Ketika planet WASP-18 b lewat di depan bintangnya, cahaya bintang yang sampai ke teleskop TESS berkurang sekitar 1%. Di notebook ini kalian akan:
1. menyusun model penurunan cahaya itu dari **satu integral**,
2. memeriksa model dengan rumus luas irisan dua lingkaran,
3. mencocokkan model dengan data TESS sungguhan, dan
4. menghitung **kerapatan bintang** hanya dari bentuk kurva cahaya.

Bagian bertanda **TUGAS** harus kalian lengkapi. Jalankan sel secara berurutan (Shift + Enter).""")

md("""## 1. Persiapan
Notebook ini memakai `numpy`, `scipy`, `matplotlib`, dan `pandas`. Semuanya sudah tersedia di Google Colab.

Unggah berkas `kurva_cahaya_terlipat_5menit.csv` ke folder kerja notebook (di Colab: ikon folder di kiri, lalu Upload). Berkas ini berisi kurva cahaya TESS sektor 2 dari 27 transit yang sudah **dilipat** (semua transit ditumpuk pada satu sumbu waktu) dan dirata-rata per 5 menit.""")

code("""import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.integrate import quad
from scipy.optimize import curve_fit

data = pd.read_csv("kurva_cahaya_terlipat_5menit.csv")
t_jam = data["waktu_jam"].values
fluks = data["fluks_ternormal"].values
galat = data["galat_fluks"].values

plt.errorbar(t_jam, fluks, yerr=galat, fmt="o", ms=3, color="k")
plt.xlabel("Waktu dari pertengahan transit (jam)")
plt.ylabel("Fluks ternormal")
plt.title("WASP-18 b, TESS sektor 2")
plt.show()""")

md("""**Pertanyaan 1.** Dari grafik, perkirakan kedalaman transit (berapa persen cahaya hilang di titik terendah) dan lama transit dalam jam.""")

md("""## 2. Geometri: busur cincin yang tertutup planet
Kita pakai jari-jari bintang sebagai satuan, jadi bintang adalah cakram berjari-jari 1. Planet adalah cakram gelap berjari-jari $p = R_p/R_*$ yang pusatnya berjarak $z$ dari pusat bintang.

Iris cakram bintang menjadi **cincin tipis** berjari-jari $r$ dan lebar $dr$. Sebagian cincin tertutup planet sepanjang busur bersudut $2\\theta(r)$. Dari aturan kosinus pada segitiga (pusat bintang, pusat planet, titik potong cincin dengan tepi planet):

$$\\theta(r)=\\begin{cases}\\pi, & r\\le p-z\\\\ \\arccos\\!\\left(\\dfrac{r^{2}+z^{2}-p^{2}}{2rz}\\right), & |z-p|<r<z+p\\\\ 0, & \\text{lainnya}\\end{cases}$$

**TUGAS 1.** Lengkapi fungsi `theta` di bawah. Ujinya ada di sel berikutnya.""")

code("""def theta(r, p, z):
    \"\"\"Setengah sudut busur cincin berjari-jari r yang tertutup planet.\"\"\"
    if z == 0:                       # planet tepat di tengah bintang
        return np.pi if r < p else 0.0
    if r <= p - z:                   # cincin seluruhnya di dalam planet
        return np.pi
    if abs(z - p) < r < z + p:       # cincin terpotong tepi planet
        ### MULAI ISIAN
        c = (r**2 + z**2 - p**2) / (2 * r * z)
        return np.arccos(np.clip(c, -1, 1))
        ### SELESAI ISIAN
    return 0.0                       # cincin tidak tersentuh planet

# Uji cepat: planet p = 0.1 di z = 0.5; cincin r = 0.5 harus tertutup paling lebar
for r in [0.39, 0.45, 0.5, 0.55, 0.61]:
    print(f"r = {r:.2f}  ->  theta = {theta(r, 0.1, 0.5):.4f} rad")""")

md("""**Pertanyaan 2.** Mengapa $\\theta$ bernilai nol untuk $r = 0.39$ dan $r = 0.61$? Gambarkan situasinya di kertas.""")

md("""## 3. Penurunan cahaya sebagai satu integral
Luas bagian cincin yang tertutup adalah $2r\\,\\theta(r)\\,dr$. Bila kecerlangan permukaan bintang $I(r)$, fraksi cahaya yang hilang adalah

$$\\Delta F(z)=\\frac{\\displaystyle\\int_{0}^{1} I(r)\\,2r\\,\\theta(r)\\,dr}{\\displaystyle\\int_{0}^{1} I(r)\\,2\\pi r\\,dr}.$$

Bintang nyata lebih redup di tepinya (**penggelapan tepi**). Kita pakai hukum kuadratik dengan $\\mu=\\sqrt{1-r^2}$:

$$I(r) = 1-u_1(1-\\mu)-u_2(1-\\mu)^2 .$$

Penyebut integral di atas bisa dihitung analitik (itu tugas Tingkat 2): hasilnya $\\pi\\,(1-u_1/3-u_2/6)$.

**TUGAS 2.** Lengkapi integran pada fungsi `penurunan_fluks`.""")

code("""def intensitas(r, u1, u2):
    mu = np.sqrt(max(1 - r**2, 0.0))
    return 1 - u1 * (1 - mu) - u2 * (1 - mu)**2

def penurunan_fluks(p, z, u1=0.0, u2=0.0):
    \"\"\"Fraksi cahaya bintang yang tertutup planet (integral numerik).\"\"\"
    titik_patah = sorted({x for x in (abs(z - p), z + p) if 0 < x < 1})
    ### MULAI ISIAN
    integran = lambda r: intensitas(r, u1, u2) * 2 * r * theta(r, p, z)
    ### SELESAI ISIAN
    pembilang, _ = quad(integran, 0, 1, points=titik_patah or None, limit=200)
    penyebut = np.pi * (1 - u1 / 3 - u2 / 6)
    return pembilang / penyebut

print("Planet di tengah, bintang seragam :", penurunan_fluks(0.1, 0.0))
print("Planet di tengah, ada penggelapan tepi (u1=0.3, u2=0.15):", penurunan_fluks(0.1, 0.0, 0.3, 0.15))""")

md("""**Pertanyaan 3.** Untuk bintang seragam hasilnya tepat $p^2 = 0{,}01$. Mengapa? Mengapa dengan penggelapan tepi hasilnya **lebih besar** dari $p^2$?""")

md("""## 4. Memeriksa model: integral vs rumus luas irisan dua lingkaran
Untuk bintang seragam, pembilang integral sama dengan luas irisan dua lingkaran berjari-jari 1 dan $p$. Rumus geometrinya sudah disediakan. Kalau fungsi kalian benar, kedua cara memberi angka yang sama.""")

code("""def luas_irisan(p, z):
    if z >= 1 + p: return 0.0
    if z <= 1 - p: return np.pi * p**2
    k0 = np.arccos((p**2 + z**2 - 1) / (2 * p * z))
    k1 = np.arccos((1 - p**2 + z**2) / (2 * z))
    return p**2 * k0 + k1 - 0.5 * np.sqrt(max(4 * z**2 - (1 + z**2 - p**2)**2, 0))

zz = np.linspace(0, 1.15, 60)
dari_integral = [penurunan_fluks(0.1, z) for z in zz]
dari_geometri = [luas_irisan(0.1, z) / np.pi for z in zz]
print("Selisih terbesar:", np.max(np.abs(np.array(dari_integral) - np.array(dari_geometri))))

plt.plot(zz, dari_geometri, "-", label="rumus luas irisan / pi")
plt.plot(zz, dari_integral, ".", label="integral 2r theta(r)")
plt.xlabel("z (jarak pusat, satuan R*)"); plt.ylabel("Delta F"); plt.legend(); plt.show()""")

md("""## 5. Dari waktu ke jarak $z(t)$
Untuk orbit lingkaran dengan periode $P$, jarak orbit ternormal $a/R_*$, dan parameter dampak $b = (a/R_*)\\cos i$:

$$z(t)=\\frac{a}{R_*}\\sqrt{\\sin^2\\phi+\\cos^2 i\\,\\cos^2\\phi},\\qquad \\phi=\\frac{2\\pi t}{P}.$$

Periode $P$ sudah kalian peroleh di Tingkat 1. Di sini kita pakai $P = 0{,}94146$ hari.""")

code("""P_hari = 0.94146

def model_kurva(t_jam, p, aR, b, u1, u2):
    cos_i = b / aR
    phi = 2 * np.pi * (t_jam / 24) / P_hari
    z = aR * np.sqrt(np.sin(phi)**2 + (cos_i * np.cos(phi))**2)
    return np.array([1 - penurunan_fluks(p, zi, u1, u2) for zi in z])

# Coba tebakan awal dan bandingkan dengan data
tebakan = [0.10, 3.5, 0.3, 0.3, 0.2]   # p, a/R*, b, u1, u2
plt.errorbar(t_jam, fluks, yerr=galat, fmt="o", ms=3, color="k", label="data")
plt.plot(t_jam, model_kurva(t_jam, *tebakan), "r-", label="tebakan awal")
plt.xlabel("Waktu (jam)"); plt.ylabel("Fluks"); plt.legend(); plt.show()""")

md("""**Pertanyaan 4.** Ubah tebakan secara manual (misalnya $p$ atau $b$) dan amati bagaimana bentuk kurva berubah. Parameter mana yang mengatur kedalaman? Mana yang mengatur lama transit dan kemiringan sisi transit?""")

md("""## 6. Mencocokkan model dengan data TESS
Sekarang biarkan komputer mencari parameter yang paling cocok dengan metode kuadrat terkecil (`curve_fit`). Proses ini butuh sekitar satu menit karena setiap evaluasi model menghitung ratusan integral.

Hasil kalian akan sedikit berbeda dari analisis lengkap dengan data 2 menit (misalnya $R_p/R_* = 0{,}0982$ dan $a/R_* = 3{,}44$). Data di sini dirata-rata per 5 menit, sehingga sisi transit tampak sedikit lebih landai daripada aslinya.""")

code("""batas_bawah = [0.05, 2.0, 0.0, 0.0, -0.5]
batas_atas  = [0.20, 6.0, 0.9, 1.0,  1.0]
popt, pcov = curve_fit(model_kurva, t_jam, fluks, p0=tebakan, sigma=galat,
                       absolute_sigma=True, bounds=(batas_bawah, batas_atas))
perr = np.sqrt(np.diag(pcov))
nama = ["Rp/R*", "a/R*", "b", "u1", "u2"]
for n, v, e in zip(nama, popt, perr):
    print(f"{n:6s} = {v:.4f} +/- {e:.4f}")

sisa = fluks - model_kurva(t_jam, *popt)
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(6, 5), gridspec_kw={"height_ratios": [3, 1]})
ax[0].errorbar(t_jam, fluks, yerr=galat, fmt="o", ms=3, color="k")
ax[0].plot(t_jam, model_kurva(t_jam, *popt), "r-")
ax[0].set_ylabel("Fluks")
ax[1].errorbar(t_jam, sisa * 1e6, yerr=galat * 1e6, fmt="o", ms=3, color="k")
ax[1].axhline(0, color="r"); ax[1].set_ylabel("Sisa (ppm)"); ax[1].set_xlabel("Waktu (jam)")
plt.show()""")

md("""## 7. Menimbang bintang dengan hukum Kepler
Hukum Kepler III, $a^3 = G M_* P^2 / (4\\pi^2)$, bila dibagi $R_*^3$ memberi kerapatan rata-rata bintang:

$$\\rho_* = \\frac{3\\pi}{G P^2}\\left(\\frac{a}{R_*}\\right)^3 .$$

**TUGAS 3.** Turunkan rumus ini di kertas (ingat $\\rho_* = M_*/(\\tfrac{4}{3}\\pi R_*^3)$), lalu lengkapi sel berikut. Gunakan satuan SI.""")

code("""G = 6.674e-11                # m^3 kg^-1 s^-2
P_detik = P_hari * 86400
aR_fit = popt[1]
### MULAI ISIAN
rho_bintang = 3 * np.pi * aR_fit**3 / (G * P_detik**2)
### SELESAI ISIAN
print(f"Kerapatan bintang WASP-18 = {rho_bintang:.0f} kg/m^3")
print("Sebagai pembanding, kerapatan rata-rata Matahari = 1410 kg/m^3")""")

md("""## 8. Diskusi dan refleksi
Jawab pertanyaan berikut di laporan kelompok kalian.

1. **Kedalaman bukan $p^2$.** Hitung $\\sqrt{\\text{kedalaman}}$ dari titik terendah model terbaik, lalu bandingkan dengan $R_p/R_*$ hasil pencocokan. Berapa persen selisihnya, dan dari bagian integral mana selisih itu muncul?
2. **Bandingkan dengan literatur.** Shporer dkk. (2019) mendapat $R_p/R_* = 0{,}09716$ dan $a/R_* = 3{,}562$ dari dua sektor TESS. Seberapa dekat hasil kalian? Sebutkan dua kemungkinan penyebab perbedaannya.
3. **Galat bukan segalanya.** Galat dari `curve_fit` hanya menghitung derau data. Pilihan analisis apa saja (yang sudah dilakukan sebelum data diberikan kepada kalian, misalnya perataan per 5 menit dan cara menarik garis dasar di luar transit) yang juga bisa menggeser hasil?
4. **Jari-jari planet.** Jika jari-jari bintang WASP-18 sekitar 1,26 jari-jari Matahari, berapa jari-jari planet dalam satuan jari-jari Jupiter? ($R_\\odot = 6{,}957\\times10^8$ m, $R_J = 7{,}149\\times10^7$ m.)
5. **Komunikasi (Sub-CPMK 14).** Siapkan satu poster atau lima menit presentasi yang menjelaskan bagaimana sebuah integral mengubah grafik cahaya menjadi ukuran planet dan kerapatan bintang.""")


def build(student):
    nb = nbf.v4.new_notebook()
    out = []
    for kind, src in cells:
        if kind == "md":
            out.append(nbf.v4.new_markdown_cell(src))
            continue
        if "### MULAI ISIAN" in src:
            pre, rest = src.split("### MULAI ISIAN", 1)
            mid, post = rest.split("### SELESAI ISIAN", 1)
            indent = pre.split("\n")[-1]
            if student:
                lines = [l for l in mid.strip("\n").split("\n")]
                blank = []
                for l in lines:
                    lead = l[: len(l) - len(l.lstrip())]
                    lhs = l.strip().split("=")[0].strip() if "=" in l and not l.strip().startswith("return") else None
                    if l.strip().startswith("return"):
                        blank.append(f"{lead}return ...   # TUGAS: kembalikan sudut theta (radian)")
                    elif lhs:
                        blank.append(f"{lead}{lhs} = ...   # TUGAS: lengkapi")
                src = pre + "# >>> TUGAS: lengkapi baris di bawah\n" + "\n".join(blank) + "\n" + indent + "# <<< akhir TUGAS" + post
            else:
                src = pre + "# >>> jawaban\n" + mid.strip("\n") + "\n" + indent + "# <<< akhir jawaban" + post
        out.append(nbf.v4.new_code_cell(src))
    nb["cells"] = out
    nb["metadata"]["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    return nb

nbf.write(build(True), "bahan/Tingkat3_Transit_WASP18_mahasiswa.ipynb")
nbf.write(build(False), "bahan/Tingkat3_Transit_WASP18_dosen.ipynb")
print("ok")
