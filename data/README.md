# Data provenance

## Raw light curve (not included here)

The analysis uses the TESS Sector 2 two-minute-cadence light curve of
WASP-18 (TIC 100100827), produced by the Science Processing Operations
Center (SPOC) pipeline and archived at the Mikulski Archive for Space
Telescopes (MAST).

The raw FITS file is public NASA data. It is not redistributed in this
repository; download it with the two-line Lightkurve snippet in the top-level
README, or from the MAST Portal (https://mast.stsci.edu) by searching for
WASP-18 and selecting the TESS SPOC time-series product ending in `_lc.fits`.
The file used here is `tess2018234235059-s0002-0000000100100827-0121-s_lc.fits`.

## Derived files (included here)

These are produced from the raw light curve by `code/siapkan_bahan.py` and are
the inputs to the teaching activities:

- `waktu_tengah_transit.csv`
  Columns: `epoch`, `t_mid_BTJD`. The mid-time of each of the 27 complete
  transits, in TESS Barycentric Julian Date (BJD minus 2457000). Used in
  Tier 1 to find the orbital period from a straight-line fit.

- `kurva_cahaya_terlipat_5menit.csv`
  Columns: `waktu_jam`, `fluks_ternormal`, `galat_fluks`. The 27 transits
  folded on the fitted period and averaged into 5-minute bins. Used in Tier 1
  (depth) and as the input to the Tier 3 notebook.

- `kurva_cahaya_terlipat_2menit.csv`
  Columns: `waktu_jam`, `fluks_ternormal`. The same folded light curve at the
  native 2-minute cadence, for plotting.
