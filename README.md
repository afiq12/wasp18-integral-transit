# Teaching the Definite Integral with TESS Transits of WASP-18 b

Supplementary code, data, and teaching materials for the manuscript:

> Agung, A., Musdar, M., & Cirua, A. A. A. "Teaching the definite integral
> with TESS transits of WASP-18 b: Model and instructional design."
> Submitted to *Momentum: Physics Education Journal* (2026).

The paper builds a transiting-exoplanet light-curve model from a single
definite integral in polar coordinates, validates it against the `batman`
code, fits it to public TESS data of WASP-18 b, and turns it into a
three-tier activity for an "Integral untuk Fisika" course.

## What is here

```
code/        Python scripts
  verifikasi_model.py    The integral transit model and its five validation tests
  analisis_wasp18.py     Full TESS Sector 2 analysis of WASP-18 b (BLS, detrend, MCMC)
  siapkan_bahan.py       Builds the teaching CSV files from the fit
  buat_notebook.py       Builds the Tier 3 student and instructor notebooks
data/        Derived data (see data/README.md for provenance)
  waktu_tengah_transit.csv          Mid-time of the 27 transits (Tier 1, period)
  kurva_cahaya_terlipat_5menit.csv  Folded light curve, 5-minute bins (Tier 1 and 3)
  kurva_cahaya_terlipat_2menit.csv  Folded light curve, 2-minute points
notebooks/   Tier 3 computational project
  Tingkat3_Transit_WASP18_mahasiswa.ipynb   Student version (three tasks to complete)
  Tingkat3_Transit_WASP18_dosen.ipynb       Instructor version (answer key)
results/
  hasil_wasp18.json      Fitted parameters with uncertainties
  gambar_wasp18.png      Figure 2 of the paper
  fig_ring_geometry.png  Figure 1 of the paper
  fig_three_tiers.png    Figure 3 of the paper
worksheet/   See worksheet/README.md for the Tier 1 spreadsheet
```

## Reproducing the results

Requires Python 3.10 or newer.

```bash
pip install -r requirements.txt
```

1. Download the TESS Sector 2 light curve of WASP-18 (not redistributed here;
   see `data/README.md`) and place it at `data/wasp18_s02_lc.fits`:

   ```python
   import lightkurve as lk
   r = lk.search_lightcurve("WASP-18", mission="TESS", author="SPOC", exptime=120)
   r[0].download().to_fits("data/wasp18_s02_lc.fits", overwrite=True)
   ```

2. Check the integral model (five tests, all should pass):

   ```bash
   python code/verifikasi_model.py
   ```

3. Run the full analysis (takes a few minutes; writes `results/hasil_wasp18.json`
   and `results/gambar_wasp18.png`):

   ```bash
   python code/analisis_wasp18.py
   ```

The fitted values will differ from the paper only at the level of the
Monte Carlo noise.

## The physics in one line

Slice the star into rings. The fraction of starlight hidden by the planet is

    dF(z) = integral of I(r) * 2 r theta(r) dr  /  integral of I(r) * 2 pi r dr

where 2 theta(r) is the arc of the ring of radius r covered by the planet.
For a uniform star this is the overlap area of two circles divided by pi;
with limb darkening the same integral gives the research-grade model.

## Citation

If you use this material, please cite the paper above. The analysis relies on
`lightkurve` (Lightkurve Collaboration 2018), `batman` (Kreidberg 2015),
`emcee` (Foreman-Mackey et al. 2013), and public TESS data.

## License

Code and teaching materials are released under the MIT License (see LICENSE).
