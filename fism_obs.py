"""
fism_obs.py - adjust a LASP FISM2 flare file with observed solar irradiances.

    python fism_obs.py FISM_60sec_2024135_v02_01.nc --start 16:51 --end 17:02     # one FISM file
    python fism_obs.py --search                                                    # find flares, pick, run

Input : a LASP FISM2 flare_hr_data file (60 s, 0.1 nm, 0-190 nm, netCDF) and the GOES flare start/end (UT).
        Or --search: asks for two dates, lists the GOES flares between them (X-class and above by default),
        and lets you pick some or all. It then downloads the FISM2 files and runs the adjustment for each flare day.
Output: output/<same file name> - same format and variables; only 'irradiance' and 'uncertainty' change.

Observations used (downloaded automatically, kept in data/):
    GOES-16/17/18/19 XRS-A, XRS-B  L2 1-min science (NOAA NCEI)  0-0.8 nm
    GOES-16/17/18/19 EUVS          L2 1-min science (NOAA NCEI)  7 lines, incl. Fe XV 28.4 nm
    SDO/EVE MEGS-B                 L2B spectra (LASP)            33-107 nm

Method (see README):
    1. Each measured FISM bin gets a correction g = ln(observed / FISM), every minute.
    2. Short gaps in the observations are bridged by interpolating g in time.
    3. Inside the flare window [start - 1 h, end + 3 h] g follows the observations minute by minute. Outside it,
       each bin keeps its median correction. A 30-min taper joins the two.
       If EVE MEGS-B observes only part of the day (before ~2018 it ran only in flare campaigns), its correction
       fades in/out over 30 min next to its observations; further away 33-107 nm stays FISM. If MEGS-B misses any
       part of the flare, a WARNING is printed and written to output/<file>_WARNING.txt.
    4. Unmeasured bins are blended from the nearest measured bins on either side, fading over ~1 nm.
       Corrections below 1% are dropped there, so those bins stay exactly FISM.
    5. Uncertainty: instrument accuracy where measured, FISM's own plus 30% where not, blended in between.
"""
import argparse, datetime, os, re, shutil, subprocess, sys, time, urllib.error, urllib.request, warnings
import numpy as np
import netCDF4
from astropy.io import fits

# =========================================================================================== settings
PRE_H, POST_H, TAPER_MIN = 1.0, 3.0, 30   # flare window: start - 1 h to end + 3 h, 30-min taper
ELL = 1.0                                 # nm: distance over which a correction fades into unmeasured bins
INFER_MIN = 0.01                          # unmeasured bins: drop corrections smaller than 1%
MODEL_ERR = 0.30                          # FISM error assumed where nothing is measured (relative, 1 sigma)
MEGSB_MIN_COVERAGE = 0.5                  # use a MEGS-B bin if it has data for half the minutes MEGS-B observed
MEGSB_LEAD_MIN = 30                       # MEGS-B starts/stops during the day: fade its correction over 30 min
MEGSB_WARN_COVERAGE = 1.0                 # warn if MEGS-B covers less than this fraction of the flare (start-end)
SEARCH_MIN_CLASS = 'X1'                   # --search lists flares of this GOES class and above
VERSION = '1.2.0'
GOES_SATS = [16, 18, 17]                  # first available = primary, the others fill its gaps
GOES_SATS_FROM_20250407 = [19, 18]        # GOES-19 replaced GOES-16 as GOES-East on 7 April 2025
XRS_RESPONSIVITY = {16: 'xrs_fm1_responsivity_renormalized.txt', 17: 'xrs_fm2_responsivity_renormalized.txt',
                    18: 'xrs_fm3_responsivity_renormalized.txt', 19: 'xrs_fm4_responsivity_renormalized.txt'}
EUVS_LINES = {'irr_256': 0.041, 'irr_284': 0.168, 'irr_304': 0.013, 'irr_1175': 0.011,   # line: cross-calibration
              'irr_1216': 0.004, 'irr_1335': 0.006, 'irr_1405': 0.007}                  # accuracy (Thiemann+ 2019)
ACC_XRS, ACC_EUVS, ACC_MEGSB = 0.10, 0.10, 0.15   # absolute accuracy (XRS and MEGS-B values are assumed)

NCEI = 'https://data.ngdc.noaa.gov/platforms/solar-space-observing-satellites/goes/goes{sat}/l2/data/{product}/{y}/{m}/'
LASP = 'https://lasp.colorado.edu/eve/data_access/eve_data/products/level2b/{y}/{doy}/'
FLSUM = 'https://data.ngdc.noaa.gov/platforms/solar-space-observing-satellites/goes/goes{sat}/l2/data/xrsf-l2-flsum_science/'
FISM_DIR = 'https://lasp.colorado.edu/eve/data_access/evewebdata/fism/flare_hr_data/netcdf/{y}/'
HERE = os.path.dirname(os.path.abspath(__file__))
warnings.filterwarnings('ignore', category=RuntimeWarning)       # NaN gaps in the observations are expected


def get(url):
    """Download a URL and return its bytes (None if it does not exist). LASP limits request rates: wait and retry."""
    for attempt in range(6):
        try:
            with urllib.request.urlopen(url, timeout=600) as r:
                body = r.read()
            if 'lasp.colorado.edu' in url:
                time.sleep(20)
            return body
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if e.code != 429:
                raise
            print('    server busy, waiting 5 minutes ...')
            time.sleep(310)
    raise RuntimeError('download failed: ' + url)


# =========================================================================================== 0. options
ap = argparse.ArgumentParser(description='Adjust a FISM2 flare file with GOES-R and SDO/EVE observations.')
ap.add_argument('fism_file', nargs='?', help='LASP FISM2 flare_hr_data netCDF file')
ap.add_argument('--start', help='GOES flare start, UT HH:MM')
ap.add_argument('--end', help='GOES flare end, UT HH:MM')
ap.add_argument('--data', default='data', help='folder for downloaded files (default: data)')
ap.add_argument('--out', default='output', help='folder for the new FISM files (default: output)')
ap.add_argument('--search', action='store_true', help='find flares between two dates, pick some or all, adjust them')
ap.add_argument('--from', dest='date_from', help='search: first date, YYYY-MM-DD (asked if not given)')
ap.add_argument('--to', dest='date_to', help='search: last date, YYYY-MM-DD (asked if not given)')
ap.add_argument('--min-class', default=SEARCH_MIN_CLASS, help=f'search: smallest class listed (default {SEARCH_MIN_CLASS})')
ap.add_argument('--pick', help="search: flares to run without asking: all, none, or numbers such as 1,3-5")
args = ap.parse_args()
if not args.search and not (args.fism_file and args.start and args.end):
    ap.error('give a FISM file with --start and --end, or use --search')

# =========================================================================================== 0b. flare search
# GOES flares between two dates, from the GOES-R XRS flare summaries (NOAA NCEI): GOES-16 first, then GOES-19,
# GOES-18, GOES-17 for flares the others missed. Classes are on the GOES-R scale (no 0.7 factor). The chosen flares
# are grouped by UT day: one FISM file per day, with one window from the first flare's start to the last one's end.
# This script is then run once per day.
if args.search:
    d_from = args.date_from or input('First date (YYYY-MM-DD): ').strip()
    d_to = args.date_to or input('Last date  (YYYY-MM-DD): ').strip()
    t_from = datetime.datetime.fromisoformat(d_from)
    t_to = datetime.datetime.fromisoformat(d_to) + datetime.timedelta(days=1)
    to_flux = lambda c: {'A': 1e-8, 'B': 1e-7, 'C': 1e-6, 'M': 1e-5, 'X': 1e-4}[c[0].upper()] * float(c[1:] or 1)
    epoch = datetime.datetime(2000, 1, 1, 12)                          # GOES-R time: seconds since this
    os.makedirs(args.data, exist_ok=True)
    flares = []
    for sat in [16, 19, 18, 17]:
        pattern = rf'sci_xrsf-l2-flsum_g{sat}_s(\d+)_e(\d+)_v[\d-]+\.nc'
        listing = get(FLSUM.format(sat=sat))
        names = sorted(set(m.group(0) for m in re.finditer(pattern, listing.decode('utf-8', 'ignore')))) if listing else []
        if not names:
            continue
        s_, e_ = re.fullmatch(pattern, names[-1]).groups()               # catalogue start and end dates
        if s_ > t_to.strftime('%Y%m%d') or e_ < t_from.strftime('%Y%m%d'):
            continue
        path = os.path.join(args.data, names[-1])
        if not os.path.exists(path):
            print('  downloading', names[-1])
            with open(path + '.part', 'wb') as f:
                f.write(get(FLSUM.format(sat=sat) + names[-1]))
            os.replace(path + '.part', path)
        with netCDF4.Dataset(path) as d:
            d.set_auto_mask(False)
            ft, status, cls, fid = d['time'][:], d['status'][:], d['flare_class'][:], d['flare_id'][:]
        rows = np.where((ft >= (t_from - epoch).total_seconds() - 86400) & (ft <= (t_to - epoch).total_seconds() + 86400))[0]
        events = {}
        for i in rows:
            e = events.setdefault(int(fid[i]), {})
            key = str(status[i]).strip()
            if key == 'EVENT_PEAK' or key not in e:                      # first start/end, last peak update
                e[key] = (epoch + datetime.timedelta(seconds=float(ft[i])), str(cls[i]).strip())
        for e in events.values():
            if 'EVENT_PEAK' not in e:
                continue
            peak, c = e['EVENT_PEAK']
            if not c or not (t_from <= peak < t_to) or to_flux(c) < to_flux(args.min_class):
                continue
            if any(abs((peak - f['peak']).total_seconds()) < 600 for f in flares):   # already listed by another GOES
                continue
            start = e.get('EVENT_START', (peak, ''))[0]
            end = e.get('EVENT_END', (peak + datetime.timedelta(minutes=30), ''))[0]
            flares.append(dict(start=start, peak=peak, end=end, cls=c, sat=sat))
    flares.sort(key=lambda f: f['peak'])
    if not flares:
        sys.exit(f'No flares of class {args.min_class} or above between {d_from} and {d_to}.')
    print(f'\nFlares of class {args.min_class} and above, {d_from} to {d_to} (GOES-R scale, times UT):')
    print('    #  date        start  peak   end    class   catalogue')
    for n, f in enumerate(flares, 1):
        print(f"  {n:3d}  {f['peak']:%Y-%m-%d}  {f['start']:%H:%M}  {f['peak']:%H:%M}  {f['end']:%H:%M}  {f['cls']:7s} GOES-{f['sat']}")
    pick = (args.pick or input('\nFlares to run, e.g. 1,3-5 or all (Enter = all, none = stop): ').strip() or 'all').lower()
    chosen = set()
    for part in pick.replace(' ', '').split(','):
        if part == 'none':
            sys.exit(0)
        elif part == 'all':
            chosen |= set(range(1, len(flares) + 1))
        elif '-' in part:
            a, b = map(int, part.split('-'))
            chosen |= set(range(a, b + 1))
        elif part:
            chosen.add(int(part))
    chosen = [flares[n - 1] for n in sorted(chosen) if 1 <= n <= len(flares)]

    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, f'flares_{d_from}_{d_to}.csv'), 'w') as f:      # list of what was run
        f.write('date,start,peak,end,class_goes_r,catalogue\n')
        for x in chosen:
            f.write(f"{x['peak']:%Y-%m-%d},{x['start']:%H:%M},{x['peak']:%H:%M},{x['end']:%H:%M},{x['cls']},GOES-{x['sat']}\n")
    days = {}
    for x in chosen:
        dd = days.setdefault(x['start'].date(), dict(start=x['start'], end=x['end'], cls=[]))
        dd['start'], dd['end'] = min(dd['start'], x['start']), max(dd['end'], x['end'])
        dd['cls'].append(x['cls'])
    for day_, dd in sorted(days.items()):
        print(f"\n=== {day_} ({' + '.join(dd['cls'])}) ===")
        pattern = rf'FISM_60sec_{day_:%Y%j}_v\d+_\d+\.nc'
        have = sorted(f for f in os.listdir(args.data) if re.fullmatch(pattern, f))
        if not have:
            listing = get(FISM_DIR.format(y=day_.year))
            names = sorted(set(re.findall(pattern, listing.decode('utf-8', 'ignore')))) if listing else []
            if not names:
                print('  no FISM2 file for this day at LASP - skipped')
                continue
            print('  downloading', names[-1])
            with open(os.path.join(args.data, names[-1] + '.part'), 'wb') as f:
                f.write(get(FISM_DIR.format(y=day_.year) + names[-1]))
            os.replace(os.path.join(args.data, names[-1] + '.part'), os.path.join(args.data, names[-1]))
            have = [names[-1]]
        end = dd['end'] if dd['end'].date() == day_ else datetime.datetime.combine(day_, datetime.time(23, 59))
        if end != dd['end']:
            print('  the flare ends after midnight; this file only covers the day it starts (window to 23:59)')
        subprocess.run([sys.executable, os.path.abspath(__file__), os.path.join(args.data, have[-1]),
                        '--start', f"{dd['start']:%H:%M}", '--end', f'{end:%H:%M}', '--data', args.data, '--out', args.out])
    sys.exit(0)

# =========================================================================================== 1. read FISM file

with netCDF4.Dataset(args.fism_file) as d:
    d.set_auto_mask(False)
    E0 = d['irradiance'][:]                      # W m-2 nm-1, float32 (1440 minutes, 1900 bins)
    U0 = d['uncertainty'][:]                     # relative 1 sigma
    wl = d['wavelength'][:].astype(float)        # bin centres, nm
    utc = d['utc'][:].astype(float)              # seconds of day
    ydoy = str(d['date'][:][0]).strip()          # YYYYDDD
E = E0.astype(float)
nt, nw = E.shape
dl = 0.1                                         # nm, bin width
day = datetime.datetime.strptime(ydoy, '%Y%j')
date, y, m, doy = day.strftime('%Y%m%d'), ydoy[:4], day.strftime('%m'), ydoy[4:]
if date >= '20250407':
    GOES_SATS = GOES_SATS_FROM_20250407
print(f'fism_obs {VERSION}: FISM2 {day:%Y-%m-%d}, flare {args.start}-{args.end} UT')

# flare window weight W: 1 inside the window, cos^2 taper, 0 outside
flare_start = int(args.start[:2]) * 3600 + int(args.start[3:5]) * 60
flare_end = int(args.end[:2]) * 3600 + int(args.end[3:5]) * 60
in_flare = (utc >= flare_start) & (utc <= flare_end)
t0, t1 = flare_start - PRE_H * 3600, flare_end + POST_H * 3600
dist = np.maximum(t0 - utc, 0) + np.maximum(utc - t1, 0)             # seconds outside the window
W = np.where(dist < TAPER_MIN * 60, 0.5 * (1 + np.cos(np.pi * dist / (TAPER_MIN * 60))), 0.0)

# =========================================================================================== 2. download observations
os.makedirs(args.data, exist_ok=True)
wanted = []
for sat in GOES_SATS:
    for kind in ['xrsf', 'euvs']:
        product = f'{kind}-l2-avg1m_science'
        wanted.append(((kind, sat), NCEI.format(sat=sat, product=product, y=y, m=m),
                       rf'sci_{kind}-l2-avg1m_g{sat}_d{date}_v[\d-]+\.nc'))
wanted.append((('megsb', 0), LASP.format(y=y, doy=doy), rf'EVS_L2B_{ydoy}_\d+_\d+\.fit\.gz'))

files = {}
for key, folder, pattern in wanted:
    have = sorted(f for f in os.listdir(args.data) if re.fullmatch(pattern, f))
    if not have:
        listing = get(folder)
        names = sorted(set(re.findall(pattern, listing.decode('utf-8', 'ignore')))) if listing else []
        if not names:
            if not key[1]:
                print('  no EVE MEGS-B data for this day')
            continue
        print('  downloading', names[-1])
        body = get(folder + names[-1])
        with open(os.path.join(args.data, names[-1] + '.part'), 'wb') as f:
            f.write(body)
        os.replace(os.path.join(args.data, names[-1] + '.part'), os.path.join(args.data, names[-1]))
        have = [names[-1]]
    files[key] = os.path.join(args.data, have[-1])

# =========================================================================================== 3. read GOES
# obs[channel][sat] = 1-min series at 1 AU, NaN where missing or flagged
obs = {c: {} for c in ['xrsa', 'xrsb'] + list(EUVS_LINES)}
primary_chan = {}
for sat in GOES_SATS:
    if ('xrsf', sat) in files:
        with netCDF4.Dataset(files[('xrsf', sat)]) as d:
            d.set_auto_mask(False)
            i = np.clip(np.round(((d['time'][:] + 43200) % 86400) / 60).astype(int), 0, nt - 1)  # epoch 2000-01-01 12 UT
            for ch in 'ab':
                x = d[f'xrs{ch}_flux'][:] * d['au_factor'][:]
                ok = (d[f'xrs{ch}_flag'][:] == 0) & np.isfinite(x) & (x > 0)
                obs['xrs' + ch][sat] = np.full(nt, np.nan)
                obs['xrs' + ch][sat][i[ok]] = x[ok]
            primary_chan[sat] = np.zeros(nt, int)
            primary_chan[sat][i] = d['xrs_primary_chan'][:]       # which XRS detector (1 or 2) is in use
    if ('euvs', sat) in files:
        with netCDF4.Dataset(files[('euvs', sat)]) as d:
            d.set_auto_mask(False)
            i = np.clip(np.round(((d['time'][:] + 43200) % 86400) / 60).astype(int), 0, nt - 1)
            bounds = d['wavelength_bounds'][:].astype(float)     # band limits of each line, nm
            for k in EUVS_LINES:
                x = d[k][:] * d['au_factor'][:]
                ok = (d[k + '_flag'][:] == 0) & np.isfinite(x) & (x > 0)
                if k == 'irr_1216':
                    ok &= d['geocorona_flag'][:] == 0              # Ly-a absorbed by the geocorona
                obs[k][sat] = np.full(nt, np.nan)
                obs[k][sat][i[ok]] = x[ok]

# one series per channel: primary satellite, gaps filled from the others (scaled to the primary)
for c in obs:
    sats = list(obs[c])
    if not sats:
        raise SystemExit(f'No GOES data for {c} on {date}.')
    series = obs[c][sats[0]].copy()
    for s in sats[1:]:
        other = obs[c][s]
        both = np.isfinite(series) & np.isfinite(other)
        scale = np.median(series[both] / other[both]) if both.sum() > 30 else 1.0
        fill = ~np.isfinite(series) & np.isfinite(other)
        series[fill] = other[fill] * scale
    obs[c] = series
xrs_sat = [s for s in GOES_SATS if s in primary_chan][0]

# =========================================================================================== 4. corrections at measured bins
g = np.full((nt, nw), np.nan)          # ln(observed / FISM)
acc2 = np.zeros(nw)                    # instrument variance (relative^2) at measured bins

# --- XRS-A and XRS-B (0-0.8 nm). XRS reports flux assuming a flat spectrum over its nominal band, so FISM is
#     folded through each detector's responsivity the same way. g = a + b*(wavelength - 0.4) below 0.8 nm, fading
#     above; a and b are solved each minute so that both channels match.
nx = 40                                                     # FISM bins 0-4 nm, where XRS has response
rows = [l.split() for l in open(os.path.join(HERE, 'responsivity', XRS_RESPONSIVITY[xrs_sat]))]
r = np.array([l for l in rows if len(l) == 5 and l[0][0].isdigit()], float)
fine = np.arange(40000) * 1e-4                              # 0-4 nm on a 1e-4 nm grid
h = {}
for j, det in enumerate(['a1', 'a2', 'b1', 'b2'], start=1):
    R = np.interp(fine, r[:, 0] / 10, r[:, j], left=0, right=0)          # responsivity, Angstrom -> nm
    lo, hi = (0.05, 0.4) if det[0] == 'a' else (0.1, 0.8)
    flat = R[(fine >= lo) & (fine <= hi)].mean()                          # flat-spectrum normalisation
    h[det] = R.reshape(nx, 1000).mean(1) * dl / flat                      # weight per FISM bin
p = primary_chan[xrs_sat]
hA = np.where(((p & 3) == 2)[:, None], h['a2'], h['a1'])                  # detector in use, per minute
hB = np.where(((p & 12) == 8)[:, None], h['b2'], h['b1'])

xw = wl[:nx]
fade = np.exp(-np.clip(xw - 0.75, 0, None) / ELL)          # 1 below 0.8 nm, fades above (same as step 6)
u, v = fade, np.where(xw < 0.8, xw - 0.4, 0.35) * fade
OA, OB = obs['xrsa'], obs['xrsb']
a, b = np.zeros(nt), np.zeros(nt)
for it in range(30):                                       # Newton iterations, all minutes at once
    Ex = E[:, :nx] * np.exp(a[:, None] * u + b[:, None] * v)
    PA, PB = (hA * Ex).sum(1), (hB * Ex).sum(1)
    rA, rB = np.log(OA / PA), np.log(OB / PB)
    Aa, Ab = (hA * Ex * u).sum(1) / PA, (hA * Ex * v).sum(1) / PA
    Ba, Bb = (hB * Ex * u).sum(1) / PB, (hB * Ex * v).sum(1) / PB
    det = Aa * Bb - Ab * Ba
    both = np.isfinite(OA)                                 # both channels: solve a and b; XRS-B only: a only
    da = np.where(both, (rA * Bb - Ab * rB) / det, rB / Ba)
    db = np.where(both, (Aa * rB - rA * Ba) / det, 0.0)
    a += np.nan_to_num(np.clip(da, -1, 1))
    b += np.nan_to_num(np.clip(db, -5, 5))
xrs_bins = np.where(xw < 0.8)[0]
g[:, xrs_bins] = a[:, None] + b[:, None] * (xw[xrs_bins] - 0.4)
g[~np.isfinite(OB), :nx] = np.nan
acc2[xrs_bins] = ACC_XRS ** 2

# --- EUVS lines: one ratio per band, applied to every bin in the band
for n, k in enumerate(EUVS_LINES):
    lo, hi = bounds[n]
    frac = np.clip((np.minimum(wl + dl / 2, hi) - np.maximum(wl - dl / 2, lo)) / dl, 0, 1)   # bin fraction in band
    band = frac > 0
    fism_band = (E[:, band] * frac[band]).sum(1) * dl
    g[:, band] = np.log(obs[k] / fism_band)[:, None]
    acc2[band] = ACC_EUVS ** 2 + EUVS_LINES[k] ** 2

# --- MEGS-B: EVE spectra (0.02 nm) averaged into the 0.1 nm FISM bins; one ratio per bin
megsb = np.zeros(nw, bool)
R = np.full((nt, nw), np.nan)                                           # MEGS-B irradiance on the FISM grid
if ('megsb', 0) in files:
    with fits.open(files[('megsb', 0)]) as f:
        ewl = np.asarray(f['SPECTRUMMETA'].data['WAVELENGTH'], float)
        sod = np.asarray(f['SPECTRUM'].data['SOD'])
        irr = np.asarray(f['SPECTRUM'].data['IRRADIANCE'], float)
        flags = np.asarray(f['SPECTRUM'].data['BIN_FLAGS'])
    irr[(irr <= 0) | (flags == 255)] = np.nan                          # 255 = missing
    spec = np.full((nt, ewl.size), np.nan)
    spec[(sod // 60).astype(int)] = irr
    fism_bin = np.floor(ewl / dl + 1e-6).astype(int)
    for k in np.unique(fism_bin):
        sub = fism_bin == k
        if k < 0 or k >= nw or sub.sum() != 5:
            continue
        good = np.isfinite(spec[:, sub]).sum(1) >= 4                       # at least 4 of the 5 EVE bins
        R[good, k] = np.nanmean(spec[good][:, sub], 1)
    on = np.isfinite(R).any(1)                                              # minutes MEGS-B observed
    if on.any():
        megsb = np.isfinite(R[on]).mean(0) >= MEGSB_MIN_COVERAGE
    R[:, ~megsb] = np.nan
    g[:, megsb] = np.log(R[:, megsb] / E[:, megsb])
    dg = np.diff(g[:, megsb], axis=0)
    noise = 1.4826 * np.nanmedian(np.abs(dg - np.nanmedian(dg, 0)), 0) / np.sqrt(2)   # minute-to-minute scatter
    acc2[megsb] = ACC_MEGSB ** 2 + noise ** 2

# =========================================================================================== 5. fill gaps in time, apply window
measured = np.isfinite(g).sum(0) >= 2
t = np.arange(nt)
for j in np.where(measured)[0]:
    ok = np.isfinite(g[:, j])
    fill = ~ok if not megsb[j] else ~ok & (t > t[ok][0]) & (t < t[ok][-1])   # MEGS-B: only between observations
    g[fill, j] = np.interp(t[fill], t[ok], g[ok, j])
outside = W == 0
baseline = np.nan_to_num(np.nanmedian(g[outside][:, measured], 0)) if outside.any() else np.zeros(measured.sum())

# MEGS-B observing only part of the day: next to its first (last) observation, fade its correction in (out) over
# MEGSB_LEAD_MIN minutes. The fade uses the smaller of (a) the observed obs/FISM ratio and (b) the change that takes
# FISM to the observed level, and nothing if they disagree in sign. So it never moves FISM further than either
# supports (no false dips where FISM spikes, no early rise where lines brighten). Further away: plain FISM.
cover = np.ones((nt, nw))                     # how much each cell rests on its observation (used for uncertainty)
for j in np.where(megsb & measured)[0]:
    ok = np.where(np.isfinite(g[:, j]))[0]
    cover[:, j] = 0.0
    cover[ok[0]:ok[-1] + 1, j] = 1.0
    for edge, side in ((ok[0], -1), (ok[-1], 1)):
        k = slice(edge, edge + 3) if side < 0 else slice(edge - 2, edge + 1)
        level, ratio = np.nanmedian(R[k, j]), np.nanmedian(g[k, j])
        for d in range(1, MEGSB_LEAD_MIN + 1):
            tt = edge + side * d
            if tt < 0 or tt >= nt:
                break
            to_level = np.log(level / E[tt, j])
            y = np.sign(ratio) * min(abs(ratio), abs(to_level)) if np.sign(ratio) == np.sign(to_level) else 0.0
            w = 0.5 * (1 + np.cos(np.pi * d / MEGSB_LEAD_MIN))
            g[tt, j], cover[tt, j] = w * y, w
g[:, measured] = np.nan_to_num(g[:, measured])                         # no observation: plain FISM
g[:, measured] = W[:, None] * g[:, measured] + (1 - W[:, None]) * baseline

# does MEGS-B cover the flare? If not fully: same handling as above, plus a warning
warnings_out = []
hhmm = lambda i: f'{i // 60:02d}:{i % 60:02d}'
megsb_on = np.isfinite(R[:, megsb]).any(1) if megsb.any() else np.zeros(nt, bool)
coverage = megsb_on[in_flare].mean()
peak = np.where(in_flare)[0][np.nanargmax(np.where(in_flare, obs['xrsb'], np.nan)[in_flare])]
if not megsb.any():
    warnings_out.append('No EVE MEGS-B data for this day: 33-107 nm is FISM, only nudged next to the GOES lines.')
elif coverage < MEGSB_WARN_COVERAGE:
    on_w = megsb_on & (W > 0)
    edges = np.flatnonzero(np.diff(np.r_[0, on_w.astype(int), 0]))
    spans = ', '.join(f'{hhmm(a)}-{hhmm(b - 1)}' for a, b in zip(edges[::2], edges[1::2])) or 'never'
    warnings_out.append(
        f'EVE MEGS-B covers {coverage:.0%} of the flare ({args.start}-{args.end} UT). Within the flare window it '
        f'observes {spans} UT. The highest XRS-B peak ({hhmm(peak)} UT) is {"" if megsb_on[peak] else "NOT "}covered. '
        f'Where MEGS-B is missing, 33-107 nm is FISM, fading to the MEGS-B correction over {MEGSB_LEAD_MIN} min next '
        f'to its observations. FISM artefacts in 33-107 nm (e.g. the 67.05 nm spike) remain in those minutes.')

# =========================================================================================== 6. unmeasured bins
# Blend of the nearest measured bins on each side; the weights fall off with distance (scale ELL). Next to a
# measured bin the correction is the same as that bin; far from all measurements it goes to zero (plain FISM).
closeness = measured.astype(float)          # 1 = measured, 0 = far from any measurement
near_acc2 = acc2.copy()
mi = np.where(measured)[0]
for j in np.where(~measured)[0]:
    left, right = mi[mi < j], mi[mi > j]
    if left.size and right.size:
        L, R = left[-1], right[0]
        span = np.sinh((wl[R] - wl[L]) / ELL)
        wL, wR = np.sinh((wl[R] - wl[j]) / ELL) / span, np.sinh((wl[j] - wl[L]) / ELL) / span
    elif left.size:
        L = R = left[-1]
        wL, wR = np.exp(-(wl[j] - wl[L]) / ELL), 0.0
    else:
        L = R = right[0]
        wL, wR = 0.0, np.exp(-(wl[R] - wl[j]) / ELL)
    g[:, j] = wL * g[:, L] + wR * g[:, R]
    closeness[j] = wL + wR
    near_acc2[j] = (wL * acc2[L] + wR * acc2[R]) / max(wL + wR, 1e-12)
small = ~measured[None, :] & (np.abs(np.expm1(g)) < INFER_MIN)
g[small] = 0.0                                                     # these bins stay exactly FISM

# =========================================================================================== 7. new irradiance and uncertainty
E1 = (E * np.exp(g)).astype(np.float32)
fism_var = np.log1p(np.clip(U0.astype(float), 0, 50)) ** 2 + MODEL_ERR ** 2
c = np.where(measured[None, :], cover, closeness[None, :])              # 1 = observed ... 0 = FISM only
U1 = np.sqrt(c * near_acc2 + (1 - c) * fism_var).astype(np.float32)

# =========================================================================================== 8. write and check
os.makedirs(args.out, exist_ok=True)
out = os.path.join(args.out, os.path.basename(args.fism_file))
shutil.copyfile(args.fism_file, out)                               # same file, then replace the two arrays
with netCDF4.Dataset(out, 'r+') as d:
    d['irradiance'][:] = E1
    d['uncertainty'][:] = U1
with netCDF4.Dataset(out) as d:
    d.set_auto_mask(False)
    assert np.array_equal(d['irradiance'][:], E1) and np.array_equal(d['uncertainty'][:], U1)
assert np.isfinite(E1).all() and (E1 > 0).all() and np.isfinite(U1).all() and (U1 > 0).all()
assert np.array_equal(E1[g == 0], E0[g == 0])

warn_file = os.path.splitext(out)[0] + '_WARNING.txt'
if os.path.exists(warn_file):
    os.remove(warn_file)
if warnings_out:
    with open(warn_file, 'w') as f:
        f.write(f'fism_obs {VERSION}  {os.path.basename(out)}  flare {args.start}-{args.end} UT\n\n')
        f.write('\n\n'.join(warnings_out) + '\n')
    for w_ in warnings_out:
        print('  WARNING:', w_)

inferred = ~measured[None, :] & (g != 0)
fe15 = (wl > 28.3) & (wl < 28.5)
print(f'  wrote {out}')
print(f'  measured {measured.mean():.0%} of bins, inferred {inferred.mean():.0%}, unchanged {1 - measured.mean() - inferred.mean():.0%}')
print(f'  Fe XV 28.4 nm, observed / FISM: {np.exp(np.median(g[outside][:, fe15])):.2f} outside the flare window, '
      f'{np.exp(g[W == 1][:, fe15].max()):.2f} at most inside it')
