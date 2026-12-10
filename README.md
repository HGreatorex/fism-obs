# fism-obs

Adjusts LASP FISM2 flare spectra with observed solar irradiances. It makes calibrated daily files for any days you
ask for, or one continuous series of daily files around your flares. Each flare window is scaled minute by minute to the observations, and the rest of the time to an
observed background, so there are no steps between flare and non-flare times or between days.

## Install

```bash
pip install -r requirements.txt        # Python 3.9 or newer
```

## Run

**Operational: any list of days (recommended for model inputs):**

```bash
python fism_obs.py --days 2017-09-06 2024-05-06 2024-05-10 2024-05-11 2024-05-14
```

- **Flares found automatically:** every GOES flare of class X1 and above (`--min-class M5` to widen) on each day or
  its neighbours is scaled minute by minute. A day with no such flares gets the background adjustment only.
- **Neighbours:** each day is adjusted together with one day on each side (`--bookend N`), so its levels join
  smoothly to the days around it. Only the days you ask for are written.
- **Groups:** days within a few days of each other share one series; groups far apart (here 2017 and 2024) run
  one after the other.
- **Outputs:** the adjusted files, any warnings, and a `flares_<from>_<to>.csv` per group listing the flares used.

**A series around some flares:**

```bash
python fism_obs.py --flares flares.csv
```

`flares.csv` lists the flares to scale minute by minute:

```
date,start,end
2024-05-06,05:38,06:46
2024-05-11,01:10,01:38
2024-05-14,16:46,17:01
```

- **Days covered:** from the day of the first flare to the day of the last, plus one extra day on each side
  (`--bookend N` to change). Here that is 5–15 May 2024, 11 files.
- **Downloads:** the script fetches the FISM2 files and all observations into `data/`, and writes the adjusted files
  to `output/` with the LASP names.
- **Flare times:** use the GOES start and end, not the peak.

**Search for flares instead of writing the CSV:**

```bash
python fism_obs.py --search
```

It asks for two dates and lists the GOES flares between them (X-class and above; `--min-class M5` widens it). Pick
some or all, and it runs the series as above. To skip the prompts, use `--from 2024-05-05 --to 2024-05-15 --pick all`.

**One FISM file you already have:**

```bash
python fism_obs.py FISM_60sec_2024135_v02_01.nc --start 16:46 --end 17:01
```

## What it does

Only `irradiance` and `uncertainty` change. Variables, attributes, grids and compression are identical to the LASP
files.

| Range | Instrument | Used as |
|---|---|---|
| 0–0.8 nm | GOES XRS-A and XRS-B (1 min) | FISM2 folded through the detector responses; level and slope matched |
| 7 bands, 0.6–1.7 nm wide: 25.6, 28.4 (Fe XV), 30.4, 117.5, 121.6 (Ly-α), 133.5, 140.5 nm | GOES EUVS (1 min) | One ratio per band |
| 33.4–106.6 nm | SDO/EVE MEGS-B (1-min spectra), or EVE's daily spectrum where those are missing | One ratio per 0.1 nm bin |
| Everything else | — | Blended from the nearest measured bins, fading over ~1 nm; far away, plain FISM2 |

- **Inside each flare window** [start − 1 h, end + 3 h], the correction follows the 1-minute observations.
- **Everywhere else** it is the background correction:
  - **Daily level:** each measured bin's daily level, which is the median of the 1-minute ratios outside the flare
    windows. Days without EVE 1-minute spectra use EVE's daily spectrum instead, and days with no EVE data at all
    interpolate from the neighbouring days.
  - **Joined across days:** each level is pinned at noon and joined linearly to the next day's, so nothing jumps at
    midnight.
  - **Slow trend:** one common trend for all wavelengths, from the GOES 1-minute ratios smoothed with a 3-hour
    running median.
  - **FISM2's own variability is kept:** smaller flares outside the chosen windows keep FISM2's shape on top of the
    observed level.
- **Joins:** a 30-minute taper joins each window to the background.
- **Uncertainty (relative 1σ):** instrument accuracy where measured, FISM2's own plus 30% where not, and a blend of
  the two in between.

`--background constant` gives one fixed correction per day instead (the 1.2 behaviour), for comparison. All settings
are at the top of `fism_obs.py`.

## Warnings

The script prints a `WARNING` and writes `output/<file>_WARNING.txt` if EVE MEGS-B misses part of a flare, or if a day
has no EVE data. The file is still written. Where MEGS-B is missing, 33–107 nm follows the background (EVE's daily
level), not the flare.

## Limits

- **Flares outside the chosen windows:** they keep FISM2's flare shape, including its known errors. These are X-rays
  too low at the peak and single-bin spikes such as 67.05 nm. To scale them too, list them (for example
  `--search ... --pick all`).
- **One trend for all wavelengths:** outside the flare windows, a line that changes differently from the rest over a
  day is followed only at the daily level. Example: on 6 Sep 2017, Fe XV is 5–7% high before the flares and up to 6%
  low in the EUV late phase after the window ends.
- **Spectral detail:** within each GOES band only the total is measured, and the shape inside the band is FISM2's.
  Only MEGS-B is spectrally resolved.
- **Unobserved ranges:** 6–22 nm and 150–190 nm are not observed. They stay FISM2 apart from the fade from
  neighbouring bins.
- **Assumed accuracies:** the XRS and MEGS-B values are assumptions; the EUVS values are from Thiemann et al. (2019).
- **Dates:** GOES-R era only (2017 onwards). Until 7 April 2025 the primary satellite is GOES-16, after that GOES-19;
  GOES-17 and GOES-18 fill gaps.
- **EVE coverage:** before about 2018, MEGS-B only observed in flare campaigns, so the background there relies more
  on EVE's daily spectra.

## Versions

- **1.4.0:** operational mode `--days`: any list of days, flares found automatically, neighbours used but not
  written.
- **1.3.1:** EVE MEGS-B minutes more than 10% below their 31-minute running median are dropped. EVE can read low next
  to its own data gaps without flagging it (8 minutes on 5 May 2024).
- **1.3.0:** continuous series of daily files (`--flares`, and `--search` now runs a series). Adds the observed
  background with no steps at midnight or at window edges, and uses EVE daily spectra where 1-minute spectra are
  missing.
- **1.2.0:** `--search` mode; GOES-17 and GOES-19.
- **1.1.0:** part-time EVE MEGS-B coverage handled, with warnings.
- **1.0.0:** first version.

## Files

- `fism_obs.py`: the script.
- `responsivity/`: GOES-R XRS detector responses (FM1 = GOES-16, FM2 = GOES-17, FM3 = GOES-18, FM4 = GOES-19).
- `requirements.txt`: numpy, netCDF4, astropy, pandas.
