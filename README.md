# fism-obs

Adjusts a LASP FISM2 flare spectrum with observed solar irradiances. Give it a FISM2 file and the flare times, or
search for flares between two dates. It returns the same file with the irradiance scaled to GOES-R and SDO/EVE
measurements.

## Install

```bash
pip install -r requirements.txt        # Python 3.9 or newer
```

## Run

**Search for flares (easiest):**

```bash
python fism_obs.py --search
```

It asks for a first and last date and lists the GOES flares between them, X-class and above:

```
    #  date        start  peak   end    class   catalogue
    1  2017-09-06  08:52  09:10  09:17  X3.2    GOES-16
    2  2017-09-06  11:52  12:02  12:10  X14.6   GOES-16
    ...
Flares to run, e.g. 1,3-5 or all (Enter = all, none = stop):
```

For the flares you pick, it downloads the FISM2 file and the observations and writes the adjusted files to `output/`.
It also writes `output/flares_<first>_<last>.csv`, listing what was run.

- **Same-day flares:** flares on the same UT day share one file and one window, from the first start to the last end.
- **Catalogue:** the list comes from the GOES-R XRS flare summaries at NOAA NCEI (GOES-16 from Feb 2017, then GOES-19
  from Apr 2025, with GOES-17/18 filling gaps). Classes are on the GOES-R scale, so flares before 2020 are higher than
  their historical SWPC classes (e.g. X9.3 is X14.6).
- **Without prompts:** `--from 2017-09-04 --to 2017-09-11 --pick all` (or `--pick 1,3-5`). Change the class limit with
  `--min-class M5`.

**One FISM file you already have:**

```bash
python fism_obs.py FISM_60sec_2024135_v02_01.nc --start 16:51 --end 17:02
```

- **FISM2 file:** a LASP `flare_hr_data` netCDF file (60 s, 0.1 nm), from
  https://lasp.colorado.edu/eve/data_access/evewebdata/fism/flare_hr_data/netcdf/
- **`--start`, `--end`:** GOES flare start and end time (UT), as in the GOES flare list.
- **Downloads:** the observations are downloaded into `data/` on the first run, about 70 MB per day. LASP limits
  download rates, so the first run can take a few minutes. Later runs take about 30 s.
- **Output:** the new file is written to `output/` with the same name as the input.
- **Options:** `--data DIR` and `--out DIR` change those two folders.

## What it does

Only `irradiance` and `uncertainty` change. Variables, attributes, grids and compression are identical to the LASP file.

| Range | Instrument (L2, 1 min) | How it is used |
|---|---|---|
| 0–0.8 nm | GOES XRS-A and XRS-B | FISM2 is folded through the detector responses, and its level and slope are matched to both channels |
| 7 bands, 0.6–1.7 nm wide: 25.6, 28.4 (Fe XV), 30.4, 117.5, 121.6 (Ly-α), 133.5, 140.5 nm | GOES EUVS | One ratio per band, applied across the band |
| 33.4–106.6 nm | SDO/EVE MEGS-B | One ratio per 0.1 nm bin |
| Everything else | — | Blended from the nearest measured bins, fading over about 1 nm. Changes under 1% are dropped, so far from any measurement the bins stay exactly FISM2 |

- **Time:** inside the window [start − 1 h, end + 3 h], the correction follows the observations minute by minute.
  Outside it, each bin keeps its median correction. A 30-minute taper joins the two. Gaps in the observations are
  bridged by interpolating in time.
- **Uncertainty (relative 1σ):** where measured, it is the instrument accuracy (XRS 10%, EUVS 10–20%, MEGS-B 15%
  plus noise). Where nothing is measured, it is FISM2's own uncertainty plus 30%. Between the two it is blended. It is
  larger than LASP's on purpose, because FISM2 differs from the observations by that much.

- **EVE MEGS-B part-time:** before about 2018, MEGS-B only observed in flare campaigns, which start after a flare
  has begun. The script handles this automatically:
  - A MEGS-B bin is used if it has data for at least half the minutes MEGS-B observed that day.
  - Next to its first and last observations, the MEGS-B correction fades in and out over 30 minutes. The fade uses
    the smaller of the observed ratio and the change to the observed level, and none if they disagree, so it never
    creates false dips or early rises.
  - Further away, 33–107 nm stays FISM2.

All settings are at the top of `fism_obs.py`.

## Warnings

If EVE MEGS-B misses any part of the flare (start to end), or has no data that day, the script still writes the file
as above. It also:

- prints `WARNING: ...` with the coverage (for example "covers 70% of the flare"), the times MEGS-B observed, and
  whether the highest XRS-B peak is covered;
- writes the same text to `output/<file>_WARNING.txt`, next to the FISM file.

Minutes without MEGS-B keep FISM2's 33–107 nm, including its known single-bin spikes (e.g. 67.05 nm), so check the
warning before using those minutes. To warn only below some coverage, for example half the flare, set
`MEGSB_WARN_COVERAGE = 0.5`.

## Limits

- **Spectral detail:** within each GOES band only the total is measured, and the shape inside the band is FISM2's.
  Only MEGS-B is spectrally resolved.
- **No observations at 6–22 nm and 150–190 nm,** so those ranges stay FISM2.
- **Assumed accuracies:** the XRS and MEGS-B values are assumptions. The EUVS values are from Thiemann et al. (2019).
- **One flare window per file:** for two flares on one day, give the first flare's start and the last flare's end.
- **GOES-R era only (2017 onwards).** Until 7 April 2025 the primary satellite is GOES-16, with GOES-18 and GOES-17
  filling gaps. After that it is GOES-19, with GOES-18 filling gaps. If a day has no MEGS-B spectra, the script runs
  with GOES only.
- **One UT day per file:** a flare that runs past midnight is cut at 23:59 (search mode says so).

## Versions

- **1.2.0:** `--search` mode, which finds flares between two dates, lets you pick some or all, then downloads and
  adjusts them. Adds GOES-17 and GOES-19 (XRS responsivities FM2 and FM4), so any date from 2017 onwards works.
- **1.1.0:** handles part-time EVE MEGS-B coverage (as on 6, 7 and 10 Sep 2017) and warns when the flare is not fully
  covered. The 6 and 11 May 2024 files are unchanged. 14 May 2024 changes by under 1%, because MEGS-B has gaps late
  that day.
- **1.0.0:** first version.

## Adding an instrument

Section 4 of `fism_obs.py` has one block per instrument. Each block sets `g = ln(observed / FISM)` at the bins the
instrument measures, and sets `acc2`, its variance. A new instrument is a new block of the same form.

## Files

- `fism_obs.py`: the script.
- `responsivity/`: GOES-R XRS detector responses (FM1 = GOES-16, FM2 = GOES-17, FM3 = GOES-18, FM4 = GOES-19).
- `requirements.txt`: the Python packages it needs.
