"""
fism_obs.py - adjust LASP FISM2 flare files with observed solar irradiances.

    python fism_obs.py --days 2017-09-06 2024-05-06 2024-05-10                       # operational: any days
    python fism_obs.py --flares flares.csv                                         # a series around chosen flares
    python fism_obs.py --search                                                    # find flares, pick, run a series
    python fism_obs.py FISM_60sec_2024135_v02_01.nc --start 16:51 --end 17:02     # one day, one flare

Operational mode (--days): each requested day is adjusted with its neighbours (one day each side), so the background
joins smoothly; every GOES flare of --min-class (default X1) and above in that span is scaled minute by minute.
Only the requested days are written.

Input : a LASP FISM2 flare_hr_data file (60 s, 0.1 nm, 0-190 nm, netCDF) and the GOES flare start/end (UT); or a
        list of flares (CSV: date,start,end) - then every day from the first flare to the last, plus BOOKEND_DAYS on
        each side, is adjusted as one continuous series; or --search, which lists GOES flares between two dates and
        lets you pick some or all.
Output: output/<same file names> - same format and variables; only 'irradiance' and 'uncertainty' change.

Observations used (downloaded automatically, kept in data/):
    GOES-16/17/18/19 XRS-A, XRS-B  L2 1-min science (NOAA NCEI)  0-0.8 nm
    GOES-16/17/18/19 EUVS          L2 1-min science (NOAA NCEI)  7 lines, incl. Fe XV 28.4 nm
    SDO/EVE MEGS-B                 L2B 1-min spectra (LASP)      33-107 nm
    SDO/EVE                        L3 daily spectra (LASP)       33-107 nm, used on days without 1-min spectra

Method (see README):
    1. Each measured FISM bin gets a correction g = ln(observed / FISM), every minute.
    2. Inside each flare window [start - 1 h, end + 3 h] g follows the observations minute by minute.
    3. Everywhere else g is the background correction: each day's level (median outside the flare windows; EVE's
       daily spectrum for 33-107 nm), joined smoothly from one day to the next (anchored at noon), plus one common
       slow trend from the GOES 1-min ratios (3-h running median). A 30-min taper joins window and background.
    4. Unmeasured bins are blended from the nearest measured bins on either side, fading over ~1 nm.
       Corrections below 1% are dropped there, so those bins stay exactly FISM.
    5. Uncertainty: instrument accuracy where measured, FISM's own plus 30% where not, blended in between.
    If EVE MEGS-B misses part of a flare, a WARNING is printed and written to output/<file>_WARNING.txt.
"""
import argparse, datetime, os, re, shutil, subprocess, sys, time, urllib.error, urllib.request, warnings
import numpy as np
import netCDF4
import pandas as pd
from astropy.io import fits

# =========================================================================================== settings
PRE_H, POST_H, TAPER_MIN = 1.0, 3.0, 30   # flare window: start - 1 h to end + 3 h, 30-min taper
BACKGROUND = 'dynamic'                    # 'dynamic': daily levels joined smoothly + common GOES trend
                                          # 'constant': one fixed correction per day (version 1.2 behaviour)
BG_SMOOTH_H = 3.0                         # running median of the GOES trend, hours
BOOKEND_DAYS = 1                          # series: days added before the first and after the last flare
ELL = 1.0                                 # nm: distance over which a correction fades into unmeasured bins
INFER_MIN = 0.01                          # unmeasured bins: drop corrections smaller than 1%
MODEL_ERR = 0.30                          # FISM error assumed where nothing is measured (relative, 1 sigma)
MEGSB_MIN_COVERAGE = 0.5                  # use a MEGS-B bin if it has data for half the minutes MEGS-B observed
MEGSB_LEAD_MIN = 30                       # MEGS-B starts/stops in a flare window: fade its correction over 30 min
MEGSB_WARN_COVERAGE = 1.0                 # warn if MEGS-B covers less than this fraction of a flare (start-end)
MEGSB_DIP_MAX = 0.10                      # drop MEGS-B minutes >10% below their 31-min running median (glitches)
SEARCH_MIN_CLASS = 'X1'                   # --search lists flares of this GOES class and above
VERSION = '1.4.0'
GOES_SATS = [16, 18, 17]                  # first available = primary, the others fill its gaps
GOES_SATS_FROM_20250407 = [19, 18]        # GOES-19 replaced GOES-16 as GOES-East on 7 April 2025
XRS_RESPONSIVITY = {16: 'xrs_fm1_responsivity_renormalized.txt', 17: 'xrs_fm2_responsivity_renormalized.txt',
                    18: 'xrs_fm3_responsivity_renormalized.txt', 19: 'xrs_fm4_responsivity_renormalized.txt'}
EUVS_LINES = {'irr_256': 0.041, 'irr_284': 0.168, 'irr_304': 0.013, 'irr_1175': 0.011,   # line: cross-calibration
              'irr_1216': 0.004, 'irr_1335': 0.006, 'irr_1405': 0.007}                  # accuracy (Thiemann+ 2019)
ACC_XRS, ACC_EUVS, ACC_MEGSB = 0.10, 0.10, 0.15   # absolute accuracy (XRS and MEGS-B values are assumed)

NCEI = 'https://data.ngdc.noaa.gov/platforms/solar-space-observing-satellites/goes/goes{sat}/l2/data/{product}/{y}/{m}/'
LASP = 'https://lasp.colorado.edu/eve/data_access/eve_data/products/level2b/{y}/{doy}/'
LASP_L3 = 'https://lasp.colorado.edu/eve/data_access/eve_data/products/level3/{y}/'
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


def fetch(folder, pattern, data_dir, listing_cache={}):
    """Newest file matching `pattern` in a web folder, downloaded into data_dir once. Returns the path or None."""
    have = sorted(f for f in os.listdir(data_dir) if re.fullmatch(pattern, f))
    if have:
        return os.path.join(data_dir, have[-1])
    if folder not in listing_cache:
        listing = get(folder)
        listing_cache[folder] = listing.decode('utf-8', 'ignore') if listing else ''
    names = sorted(set(m.group(0) for m in re.finditer(pattern, listing_cache[folder])))
    if not names:
        return None
    print('  downloading', names[-1])
    path = os.path.join(data_dir, names[-1])
    with open(path + '.part', 'wb') as f:
        f.write(get(folder + names[-1]))
    os.replace(path + '.part', path)
    return path


# =========================================================================================== 0. options
ap = argparse.ArgumentParser(description='Adjust FISM2 flare files with GOES-R and SDO/EVE observations.')
ap.add_argument('fism_file', nargs='?', help='LASP FISM2 flare_hr_data netCDF file (one-day mode)')
ap.add_argument('--days', nargs='+', help='operational: days to produce, YYYY-MM-DD (any number, any order)')
ap.add_argument('--start', help='one-day mode: GOES flare start, UT HH:MM')
ap.add_argument('--end', help='one-day mode: GOES flare end, UT HH:MM')
ap.add_argument('--flares', help='series mode: CSV with columns date,start,end (UT, HH:MM)')
ap.add_argument('--search', action='store_true', help='find flares between two dates, pick some or all, run a series')
ap.add_argument('--from', dest='date_from', help='search: first date, YYYY-MM-DD (asked if not given)')
ap.add_argument('--to', dest='date_to', help='search: last date, YYYY-MM-DD (asked if not given)')
ap.add_argument('--min-class', default=SEARCH_MIN_CLASS, help=f'search: smallest class listed (default {SEARCH_MIN_CLASS})')
ap.add_argument('--pick', help="search: flares to run without asking: all, none, or numbers such as 1,3-5")
ap.add_argument('--bookend', type=int, default=BOOKEND_DAYS, help=f'series: extra days each side (default {BOOKEND_DAYS})')
ap.add_argument('--background', choices=['dynamic', 'constant'], default=BACKGROUND, help=f'default {BACKGROUND}')
ap.add_argument('--data', default='data', help='folder for downloaded files (default: data)')
ap.add_argument('--out', default='output', help='folder for the new FISM files (default: output)')
args = ap.parse_args()
if not (args.days or args.search or args.flares or (args.fism_file and args.start and args.end)):
    ap.error('give --days, or --flares FILE, or --search, or a FISM file with --start and --end')
os.makedirs(args.data, exist_ok=True)
os.makedirs(args.out, exist_ok=True)
hm = lambda day, s: datetime.datetime.combine(day, datetime.time(int(s[:2]), int(s[3:5])))

# =========================================================================================== 0a. operational mode
# Each requested day is adjusted inside a short series: the day plus --bookend days on each side, so its background
# joins smoothly to its neighbours. Every GOES flare of --min-class and above in that series gets a window. Only the
# requested days are written. Requested days close together share one series; groups far apart are run one by one.
write_days = None
if args.days:
    req = sorted({datetime.date.fromisoformat(x) for x in args.days})
    groups = [[req[0]]]
    for d0 in req[1:]:
        if (d0 - groups[-1][-1]).days <= 2 * args.bookend + 1:
            groups[-1].append(d0)
        else:
            groups.append([d0])
    if len(groups) > 1:
        for gr in groups:
            subprocess.run([sys.executable, os.path.abspath(__file__), '--days', *[str(x) for x in gr],
                            '--min-class', args.min_class, '--bookend', str(args.bookend), '--background',
                            args.background, '--data', args.data, '--out', args.out], check=True)
        sys.exit(0)
    write_days = set(req)
    series_first = req[0] - datetime.timedelta(days=args.bookend)
    series_last = req[-1] + datetime.timedelta(days=args.bookend)
    args.search, args.pick = True, 'all'                            # find the flares automatically
    args.date_from, args.date_to = str(series_first), str(series_last)

# =========================================================================================== 0b. flare list
# flares: list of dict(start, end) as UT datetimes. Each gets its own window.
flares = []
if args.search:
    # GOES flares between two dates, from the GOES-R XRS flare summaries (NOAA NCEI): GOES-16 first, then GOES-19,
    # GOES-18, GOES-17 for flares the others missed. Classes are on the GOES-R scale (no 0.7 factor).
    d_from = args.date_from or input('First date (YYYY-MM-DD): ').strip()
    d_to = args.date_to or input('Last date  (YYYY-MM-DD): ').strip()
    t_from = datetime.datetime.fromisoformat(d_from)
    t_to = datetime.datetime.fromisoformat(d_to) + datetime.timedelta(days=1)
    to_flux = lambda c: {'A': 1e-8, 'B': 1e-7, 'C': 1e-6, 'M': 1e-5, 'X': 1e-4}[c[0].upper()] * float(c[1:] or 1)
    epoch = datetime.datetime(2000, 1, 1, 12)                          # GOES-R time: seconds since this
    found = []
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
            if any(abs((peak - f['peak']).total_seconds()) < 600 for f in found):   # already listed by another GOES
                continue
            start = e.get('EVENT_START', (peak, ''))[0]
            end = e.get('EVENT_END', (peak + datetime.timedelta(minutes=30), ''))[0]
            found.append(dict(start=start, peak=peak, end=end, cls=c, sat=sat))
    found.sort(key=lambda f: f['peak'])
    if not found and not args.days:
        sys.exit(f'No flares of class {args.min_class} or above between {d_from} and {d_to}.')
    if not found:
        print('    (none: background adjustment only)')
    print(f'\nFlares of class {args.min_class} and above, {d_from} to {d_to} (GOES-R scale, times UT):')
    print('    #  date        start  peak   end    class   catalogue')
    for n, f in enumerate(found, 1):
        print(f"  {n:3d}  {f['peak']:%Y-%m-%d}  {f['start']:%H:%M}  {f['peak']:%H:%M}  {f['end']:%H:%M}  {f['cls']:7s} GOES-{f['sat']}")
    pick = (args.pick or input('\nFlares to run, e.g. 1,3-5 or all (Enter = all, none = stop): ').strip() or 'all').lower()
    chosen = set()
    for part in pick.replace(' ', '').split(','):
        if part == 'none':
            sys.exit(0)
        elif part == 'all':
            chosen |= set(range(1, len(found) + 1))
        elif '-' in part:
            a_, b_ = map(int, part.split('-'))
            chosen |= set(range(a_, b_ + 1))
        elif part:
            chosen.add(int(part))
    flares = [found[n - 1] for n in sorted(chosen) if 1 <= n <= len(found)]
    with open(os.path.join(args.out, f'flares_{d_from}_{d_to}.csv'), 'w') as f:       # list of what was run
        f.write('date,start,end,peak,class_goes_r,catalogue\n')
        for x in flares:
            f.write(f"{x['start']:%Y-%m-%d},{x['start']:%H:%M},{x['end']:%H:%M},{x['peak']:%H:%M},{x['cls']},GOES-{x['sat']}\n")
elif args.flares:
    for r in pd.read_csv(args.flares, dtype=str).to_dict('records'):
        d0 = datetime.date.fromisoformat(r['date'].strip())
        s, e = hm(d0, r['start'].strip()), hm(d0, r['end'].strip())
        flares.append(dict(start=s, end=e if e >= s else e + datetime.timedelta(days=1)))

# =========================================================================================== 1. read FISM files
# One-day mode: the given file. Series mode: every day from the first flare - bookend to the last flare + bookend.
if args.fism_file and not (args.search or args.flares):
    with netCDF4.Dataset(args.fism_file) as d:
        d0 = datetime.datetime.strptime(str(d['date'][:][0]).strip(), '%Y%j').date()
    days, fism_paths = [d0], [args.fism_file]
    flares = [dict(start=hm(d0, args.start), end=hm(d0, args.end))]
    if flares[0]['end'] < flares[0]['start']:
        flares[0]['end'] += datetime.timedelta(days=1)
else:
    if args.days:
        first, last = series_first, series_last
    else:
        first = min(f['start'] for f in flares).date() - datetime.timedelta(days=args.bookend)
        last = max(f['end'] for f in flares).date() + datetime.timedelta(days=args.bookend)
    days = [first + datetime.timedelta(days=i) for i in range((last - first).days + 1)]
    fism_paths = []
    for d0 in days:
        p_ = fetch(FISM_DIR.format(y=d0.year), rf'FISM_60sec_{d0:%Y%j}_v\d+_\d+\.nc', args.data)
        if p_ is None:
            sys.exit(f'No FISM2 file for {d0} at LASP: the series must be continuous.')
        fism_paths.append(p_)
nd = len(days)
print(f'fism_obs {VERSION}: {nd} day(s) {days[0]} to {days[-1]}, {len(flares)} flare window(s), {args.background} background')

E0, U0 = [], []
for p_ in fism_paths:
    with netCDF4.Dataset(p_) as d:
        d.set_auto_mask(False)
        E0.append(d['irradiance'][:])                # W m-2 nm-1, float32 (1440 minutes, 1900 bins)
        U0.append(d['uncertainty'][:])               # relative 1 sigma
        wl = d['wavelength'][:].astype(float)        # bin centres, nm
E0, U0 = np.concatenate(E0), np.concatenate(U0)      # one time axis: minute i of day k is row k*1440 + i
E = E0.astype(float)
nt, nw = E.shape
dl = 0.1                                             # nm, bin width
t = np.arange(nt)
dayof = t // 1440
start_dt = datetime.datetime.combine(days[0], datetime.time())
minute = lambda dt_: (dt_ - start_dt).total_seconds() / 60          # series minute of a datetime

# flare window weight W: 1 inside any window, cos^2 taper, 0 outside
W = np.zeros(nt)
in_flare = []
for f in flares:
    m0, m1 = minute(f['start']), minute(f['end'])
    dist = np.maximum(m0 - PRE_H * 60 - t, 0) + np.maximum(t - m1 - POST_H * 60, 0)
    W = np.maximum(W, np.where(dist < TAPER_MIN, 0.5 * (1 + np.cos(np.pi * dist / TAPER_MIN)), 0.0))
    in_flare.append((t >= m0) & (t <= m1))
window_days = set(dayof[W > 0])

# =========================================================================================== 2. download observations
files = {}
sats_for = lambda d0: GOES_SATS_FROM_20250407 if d0 >= datetime.date(2025, 4, 7) else GOES_SATS
for k, d0 in enumerate(days):
    date = d0.strftime('%Y%m%d')
    for sat in sats_for(d0):
        for kind in ['xrsf', 'euvs']:
            folder = NCEI.format(sat=sat, product=f'{kind}-l2-avg1m_science', y=d0.year, m=f'{d0:%m}')
            p_ = fetch(folder, rf'sci_{kind}-l2-avg1m_g{sat}_d{date}_v[\d-]+\.nc', args.data)
            if p_:
                files[(kind, sat, k)] = p_
    p_ = fetch(LASP.format(y=d0.year, doy=f'{d0:%j}'), rf'EVS_L2B_{d0:%Y%j}_\d+_\d+\.fit\.gz', args.data)
    if p_:
        files[('megsb', k)] = p_
    else:
        p_ = fetch(LASP_L3.format(y=d0.year), rf'EVE_L3_{d0:%Y%j}_\d+_\d+\.fit', args.data)
        if p_:
            files[('eve_l3', k)] = p_

# =========================================================================================== 3. read GOES
# obs[channel][sat] = 1-min series at 1 AU over the whole series, NaN where missing or flagged
epoch_min = (start_dt - datetime.datetime(2000, 1, 1, 12)).total_seconds()     # GOES-R time is s since that
obs = {c: {} for c in ['xrsa', 'xrsb'] + list(EUVS_LINES)}
primary_chan = {}
bounds = None
for (kind, sat, k), path in sorted((key, p_) for key, p_ in files.items() if key[0] in ('xrsf', 'euvs')):
    with netCDF4.Dataset(path) as d:
        d.set_auto_mask(False)
        i = np.round((d['time'][:] - epoch_min) / 60).astype(int)
        keep = (i >= k * 1440) & (i < (k + 1) * 1440)
        i = i[keep]
        if kind == 'xrsf':
            for ch in 'ab':
                x = (d[f'xrs{ch}_flux'][:] * d['au_factor'][:])[keep]
                ok = (d[f'xrs{ch}_flag'][:][keep] == 0) & np.isfinite(x) & (x > 0)
                obs['xrs' + ch].setdefault(sat, np.full(nt, np.nan))[i[ok]] = x[ok]
            primary_chan.setdefault(sat, np.zeros(nt, int))[i] = d['xrs_primary_chan'][:][keep]   # detector in use
        else:
            bounds = d['wavelength_bounds'][:].astype(float) if bounds is None else bounds  # band limits, nm
            for c in EUVS_LINES:
                x = (d[c][:] * d['au_factor'][:])[keep]
                ok = (d[c + '_flag'][:][keep] == 0) & np.isfinite(x) & (x > 0)
                if c == 'irr_1216':
                    ok &= d['geocorona_flag'][:][keep] == 0                # Ly-a absorbed by the geocorona
                obs[c].setdefault(sat, np.full(nt, np.nan))[i[ok]] = x[ok]

# one series per channel and day: primary satellite, gaps filled from the others (scaled to the primary that day)
xrs_sat = np.zeros(nd, int)
for c in obs:
    series = np.full(nt, np.nan)
    for k, d0 in enumerate(days):
        rows = dayof == k
        sats = [s for s in sats_for(d0) if s in obs[c] and np.isfinite(obs[c][s][rows]).any()]
        if not sats:
            sys.exit(f'No GOES data for {c} on {d0}.')
        series[rows] = obs[c][sats[0]][rows]
        for s in sats[1:]:
            other = obs[c][s][rows]
            both = np.isfinite(series[rows]) & np.isfinite(other)
            scale = np.median(series[rows][both] / other[both]) if both.sum() > 30 else 1.0
            fill = rows & ~np.isfinite(series) & np.isfinite(obs[c][s])
            series[fill] = obs[c][s][fill] * scale
        if c == 'xrsb':
            xrs_sat[k] = [s for s in sats_for(d0) if s in primary_chan and primary_chan[s][rows].any()][0]
    obs[c] = series

# =========================================================================================== 4. corrections at measured bins
g = np.full((nt, nw), np.nan)          # ln(observed / FISM), minute by minute
acc2 = np.zeros(nw)                    # instrument variance (relative^2) at measured bins
fism_fwd = {}                          # FISM as each GOES channel sees it (for the background trend)

# --- XRS-A and XRS-B (0-0.8 nm). XRS reports flux assuming a flat spectrum over its nominal band, so FISM is
#     folded through each detector's responsivity the same way. g = a + b*(wavelength - 0.4) below 0.8 nm, fading
#     above; a and b are solved each minute so that both channels match.
nx = 40                                                     # FISM bins 0-4 nm, where XRS has response
fine = np.arange(40000) * 1e-4                              # 0-4 nm on a 1e-4 nm grid
hA, hB = np.zeros((nt, nx)), np.zeros((nt, nx))
for k in range(nd):
    rows_ = [l.split() for l in open(os.path.join(HERE, 'responsivity', XRS_RESPONSIVITY[xrs_sat[k]]))]
    r = np.array([l for l in rows_ if len(l) == 5 and l[0][0].isdigit()], float)
    h = {}
    for j, det in enumerate(['a1', 'a2', 'b1', 'b2'], start=1):
        Rr = np.interp(fine, r[:, 0] / 10, r[:, j], left=0, right=0)        # responsivity, Angstrom -> nm
        lo, hi = (0.05, 0.4) if det[0] == 'a' else (0.1, 0.8)
        flat = Rr[(fine >= lo) & (fine <= hi)].mean()                       # flat-spectrum normalisation
        h[det] = Rr.reshape(nx, 1000).mean(1) * dl / flat                   # weight per FISM bin
    rows = dayof == k
    p = primary_chan[xrs_sat[k]][rows]
    hA[rows] = np.where(((p & 3) == 2)[:, None], h['a2'], h['a1'])
    hB[rows] = np.where(((p & 12) == 8)[:, None], h['b2'], h['b1'])

xw = wl[:nx]
fade = np.exp(-np.clip(xw - 0.75, 0, None) / ELL)          # 1 below 0.8 nm, fades above (same as step 7)
u, v = fade, np.where(xw < 0.8, xw - 0.4, 0.35) * fade
OA, OB = obs['xrsa'], obs['xrsb']
fism_fwd['xrsa'], fism_fwd['xrsb'] = (hA * E[:, :nx]).sum(1), (hB * E[:, :nx]).sum(1)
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
goes_bins = np.zeros(nw, bool)
goes_bins[xrs_bins] = True

# --- EUVS lines: one ratio per band, applied to every bin in the band
for n, c in enumerate(EUVS_LINES):
    lo, hi = bounds[n]
    frac = np.clip((np.minimum(wl + dl / 2, hi) - np.maximum(wl - dl / 2, lo)) / dl, 0, 1)   # bin fraction in band
    band = frac > 0
    fism_fwd[c] = (E[:, band] * frac[band]).sum(1) * dl
    g[:, band] = np.log(obs[c] / fism_fwd[c])[:, None]
    acc2[band] = ACC_EUVS ** 2 + EUVS_LINES[c] ** 2
    goes_bins |= band

# --- EVE: MEGS-B 1-min spectra (0.02 nm) averaged into the 0.1 nm FISM bins (one ratio per bin per minute).
#     Days without them: EVE's L3 daily spectrum (the daily mean), used for that day's background level only.
megsb = np.zeros(nw, bool)
R = np.full((nt, nw), np.nan)                                           # MEGS-B irradiance on the FISM grid
l3 = {}                                                                 # day -> EVE daily spectrum on the FISM grid
for key, path in files.items():
    if key[0] not in ('megsb', 'eve_l3'):
        continue
    k = key[1]
    with fits.open(path) as f:
        if key[0] == 'megsb':
            ewl = np.asarray(f['SPECTRUMMETA'].data['WAVELENGTH'], float)
            sod = np.asarray(f['SPECTRUM'].data['SOD'])
            irr = np.asarray(f['SPECTRUM'].data['IRRADIANCE'], float)
            flags = np.asarray(f['SPECTRUM'].data['BIN_FLAGS'])
            irr[(irr <= 0) | (flags == 255)] = np.nan                  # 255 = missing
            spec = np.full((1440, ewl.size), np.nan)
            spec[(sod // 60).astype(int)] = irr
        else:
            ewl = np.asarray(f['SpectrumMeta'].data['WAVELENGTH'], float)
            spec = np.asarray(f['Data'].data['SP_IRRADIANCE'][0], float)[None, :]
            spec[spec <= 0] = np.nan
    fism_bin = np.floor(ewl / dl + 1e-6).astype(int)
    out_ = np.full((spec.shape[0], nw), np.nan)
    for j in np.unique(fism_bin):
        sub = fism_bin == j
        if j < 0 or j >= nw or sub.sum() != 5:
            continue
        good = np.isfinite(spec[:, sub]).sum(1) >= 4                       # at least 4 of the 5 EVE bins
        out_[good, j] = np.nanmean(spec[good][:, sub], 1)
    if key[0] == 'eve_l3':
        l3[k] = out_[0]
        continue
    on = np.isfinite(out_).any(1)                                           # minutes MEGS-B observed that day
    if on.any():
        use = np.isfinite(out_[on]).mean(0) >= MEGSB_MIN_COVERAGE
        # EVE sometimes reads low for a few minutes next to its own data gaps, without a flag. EUV does not dim
        # by 10% within minutes, so such minutes are treated as missing.
        total = np.nanmean(out_[:, use], 1)
        dip = total < (1 - MEGSB_DIP_MAX) * pd.Series(total).rolling(31, center=True, min_periods=5).median().to_numpy()
        if dip.any():
            print(f'  EVE MEGS-B {days[k]}: {dip.sum()} glitch minute(s) dropped')
            out_[dip] = np.nan
        out_[:, ~use] = np.nan
        R[dayof == k] = out_
        megsb |= use
g[:, megsb] = np.log(R[:, megsb] / E[:, megsb])
if megsb.any():
    dg = np.diff(g[:, megsb], axis=0)
    noise = 1.4826 * np.nanmedian(np.abs(dg - np.nanmedian(dg, 0)), 0) / np.sqrt(2)   # minute-to-minute scatter
    acc2[megsb] = ACC_MEGSB ** 2 + noise ** 2

# =========================================================================================== 5. fill gaps in time
# GOES: bridge every gap. MEGS-B: only between observations on the same day; next to its first (last) observation
# of a day, fade its correction in (out) over MEGSB_LEAD_MIN minutes, using the smaller of (a) the observed
# obs/FISM ratio and (b) the change that takes FISM to the observed level, and nothing if they disagree in sign.
# `cover` says how much each MEGS-B cell rests on its observation; the rest comes from the background (step 6).
g_raw = g[:, goes_bins].copy()                                          # unfilled GOES values, for daily levels
for j in np.where(goes_bins & (np.isfinite(g).sum(0) >= 2))[0]:
    ok = np.isfinite(g[:, j])
    g[~ok, j] = np.interp(t[~ok], t[ok], g[ok, j])
cover = np.zeros((nt, nw), np.float32)
l2b_days = [k for k in range(nd) if ('megsb', k) in files]
for j in np.where(megsb)[0]:
    for k in l2b_days:
        ok = np.where(np.isfinite(g[:, j]) & (dayof == k))[0]
        if ok.size < 2:
            continue
        fill = (t > ok[0]) & (t < ok[-1]) & ~np.isfinite(g[:, j])
        g[fill, j] = np.interp(t[fill], ok, g[ok, j])
        cover[ok[0]:ok[-1] + 1, j] = 1.0
        for edge, side in ((ok[0], -1), (ok[-1], 1)):
            kk = slice(edge, edge + 3) if side < 0 else slice(edge - 2, edge + 1)
            level, ratio = np.nanmedian(R[kk, j]), np.nanmedian(g[kk, j])
            for d_ in range(1, MEGSB_LEAD_MIN + 1):
                tt = edge + side * d_
                if tt < 0 or tt >= nt or np.isfinite(g[tt, j]):
                    break
                to_level = np.log(level / E[tt, j])
                y_ = np.sign(ratio) * min(abs(ratio), abs(to_level)) if np.sign(ratio) == np.sign(to_level) else 0.0
                w_ = 0.5 * (1 + np.cos(np.pi * d_ / MEGSB_LEAD_MIN))
                g[tt, j], cover[tt, j] = y_, w_

# =========================================================================================== 6. background
# Each day's level per measured bin: the median of the minute corrections outside the flare windows (GOES, MEGS-B),
# or EVE's daily spectrum against FISM's daily mean (days without MEGS-B 1-min spectra). Dynamic: levels are
# anchored at noon and joined linearly between days, plus one common trend tau(t): for each GOES channel, the 3-h
# running median of ln(obs/FISM) minus its daily level, outside the flare windows; tau = the median over channels.
lev = np.full((nd, nw), np.nan)
quiet = W == 0
for k in range(nd):
    rows = (dayof == k) & quiet
    if rows.sum() < 60:
        rows = (dayof == k) & (W < 1)
    lev[k, goes_bins] = np.nanmedian(g_raw[rows], 0)
    if k in l3:
        lev[k] = np.where(np.isfinite(lev[k]), lev[k], np.log(l3[k] / E[dayof == k].mean(0)))
    if megsb.any() and np.isfinite(R[rows][:, megsb]).sum(0).max() >= 60:
        lev[k, megsb] = np.nanmedian(np.log(R[rows][:, megsb] / E[rows][:, megsb]), 0)
bg_bins = np.isfinite(lev).any(0)
anchor = np.arange(nd) * 1440 + 720                                     # noon of each day
g_bg = np.zeros((nt, nw))
for j in np.where(bg_bins)[0]:
    ok = np.isfinite(lev[:, j])
    if args.background == 'dynamic':
        g_bg[:, j] = np.interp(t, anchor[ok], lev[ok, j])
    else:
        nearest = np.argmin(np.abs(np.arange(nd)[:, None] - np.where(ok)[0][None, :]), 1)   # missing day: nearest
        g_bg[:, j] = lev[np.where(ok)[0][nearest], j][dayof]
tau = np.zeros(nt)
if args.background == 'dynamic':
    resid = []
    for c in obs:
        r_ = np.log(obs[c] / fism_fwd[c])
        dlev = np.array([np.nanmedian(r_[(dayof == k) & quiet]) for k in range(nd)])
        ok = np.isfinite(dlev)
        if ok.sum() == 0:
            continue
        x = np.where(quiet, r_ - np.interp(t, anchor[ok], dlev[ok]), np.nan)
        win = int(BG_SMOOTH_H * 60) | 1
        resid.append(pd.Series(x).rolling(win, center=True, min_periods=win // 6).median().to_numpy())
    tau = np.nanmedian(np.array(resid), 0)
    ok = np.isfinite(tau)
    tau = np.interp(t, t[ok], tau[ok]) if ok.any() else np.zeros(nt)
    g_bg[:, bg_bins] += tau[:, None]

# =========================================================================================== 7. join window and background
# Inside the windows: GOES bins follow the minute corrections; MEGS-B bins follow them where observed (cover) and
# the background elsewhere; bins with only EVE daily data follow the background. Outside: background everywhere.
measured = bg_bins | goes_bins | megsb
direct = np.where(goes_bins[None, :], g, g_bg)
direct[:, megsb] = cover[:, megsb] * np.nan_to_num(g[:, megsb]) + (1 - cover[:, megsb]) * g_bg[:, megsb]
direct = np.nan_to_num(direct)
g = np.zeros((nt, nw))
g[:, measured] = W[:, None] * direct[:, measured] + (1 - W[:, None]) * g_bg[:, measured]
del direct

# background uncertainty at measured bins: instrument accuracy plus how far the minute corrections scatter about
# the smooth background (GOES bins); EVE bins: MEGS-B accuracy
bg_var = acc2.copy()
bg_var[megsb | (bg_bins & ~goes_bins)] = ACC_MEGSB ** 2
sc = g_raw - g_bg[:, goes_bins]
sc = np.where(quiet[:, None], sc, np.nan)
bg_var[goes_bins] += np.nan_to_num((1.4826 * np.nanmedian(np.abs(sc - np.nanmedian(sc, 0)), 0)) ** 2)

# does MEGS-B cover each flare? If not fully: background there, plus a warning
warnings_out = {}
hhmm = lambda i: f'{days[i // 1440]:%Y-%m-%d} {i % 1440 // 60:02d}:{i % 60:02d}'
megsb_on = np.isfinite(R[:, megsb]).any(1) if megsb.any() else np.zeros(nt, bool)
for f, fl in zip(flares, in_flare):
    if not fl.any():
        continue
    coverage = megsb_on[fl].mean()
    peak = np.where(fl)[0][np.nanargmax(np.where(fl, obs['xrsb'], np.nan)[fl])]
    k = int(dayof[np.where(fl)[0][0]])
    if not megsb_on[fl].any() and coverage < MEGSB_WARN_COVERAGE:
        warnings_out.setdefault(k, []).append(
            f'No EVE MEGS-B 1-min spectra during the flare {f["start"]:%H:%M}-{f["end"]:%H:%M} UT: 33-107 nm follows '
            f'the background (EVE daily level), not the flare.')
    elif coverage < MEGSB_WARN_COVERAGE:
        on_w = megsb_on & (W > 0) & (dayof == k)
        edges = np.flatnonzero(np.diff(np.r_[0, on_w.astype(int), 0]))
        spans = ', '.join(f'{hhmm(a_)[-5:]}-{hhmm(b_ - 1)[-5:]}' for a_, b_ in zip(edges[::2], edges[1::2])) or 'never'
        warnings_out.setdefault(k, []).append(
            f'EVE MEGS-B covers {coverage:.0%} of the flare ({f["start"]:%H:%M}-{f["end"]:%H:%M} UT). Within the flare '
            f'window it observes {spans} UT. The highest XRS-B peak ({hhmm(peak)[-5:]} UT) is '
            f'{"" if megsb_on[peak] else "NOT "}covered. Where MEGS-B is missing, 33-107 nm follows the background, '
            f'fading to the MEGS-B correction over {MEGSB_LEAD_MIN} min next to its observations.')
for k in range(nd):
    if not np.isfinite(lev[k, megsb | (bg_bins & (wl > 33) & (wl < 107))]).any():
        warnings_out.setdefault(k, []).append('No EVE spectra this day: the 33-107 nm background level is '
                                              'interpolated from the neighbouring days.')

# =========================================================================================== 8. unmeasured bins
# Blend of the nearest measured bins on each side; the weights fall off with distance (scale ELL). Next to a
# measured bin the correction is the same as that bin; far from all measurements it goes to zero (plain FISM).
closeness = measured.astype(float)          # 1 = measured, 0 = far from any measurement
near_acc2 = bg_var.copy()
mi = np.where(measured)[0]
for j in np.where(~measured)[0]:
    left, right = mi[mi < j], mi[mi > j]
    if left.size and right.size:
        L, Rj = left[-1], right[0]
        span = np.sinh((wl[Rj] - wl[L]) / ELL)
        wL, wR = np.sinh((wl[Rj] - wl[j]) / ELL) / span, np.sinh((wl[j] - wl[L]) / ELL) / span
    elif left.size:
        L = Rj = left[-1]
        wL, wR = np.exp(-(wl[j] - wl[L]) / ELL), 0.0
    else:
        L = Rj = right[0]
        wL, wR = 0.0, np.exp(-(wl[Rj] - wl[j]) / ELL)
    g[:, j] = wL * g[:, L] + wR * g[:, Rj]
    closeness[j] = wL + wR
    near_acc2[j] = (wL * bg_var[L] + wR * bg_var[Rj]) / max(wL + wR, 1e-12)
small = ~measured[None, :] & (np.abs(np.expm1(g)) < INFER_MIN)
g[small] = 0.0                                                     # these bins stay exactly FISM

# =========================================================================================== 9. new irradiance and uncertainty
E1 = (E * np.exp(g)).astype(np.float32)
fism_var = np.log1p(np.clip(U0.astype(float), 0, 50)) ** 2 + MODEL_ERR ** 2
obs_w = np.where(goes_bins[None, :], W[:, None], W[:, None] * cover)          # weight of the minute observation
U1 = np.where(measured[None, :], np.sqrt(obs_w * acc2 + (1 - obs_w) * bg_var),
              np.sqrt(closeness * near_acc2 + (1 - closeness) * fism_var)).astype(np.float32)
del obs_w

# =========================================================================================== 10. write and check
for k, (d0, src) in enumerate(zip(days, fism_paths)):
    if write_days is not None and d0 not in write_days:            # operational mode: neighbours are not written
        continue
    rows = dayof == k
    out = os.path.join(args.out, os.path.basename(src))
    shutil.copyfile(src, out)                                      # same file, then replace the two arrays
    with netCDF4.Dataset(out, 'r+') as d:
        d['irradiance'][:] = E1[rows]
        d['uncertainty'][:] = U1[rows]
    with netCDF4.Dataset(out) as d:
        d.set_auto_mask(False)
        assert np.array_equal(d['irradiance'][:], E1[rows]) and np.array_equal(d['uncertainty'][:], U1[rows])
    assert np.isfinite(E1[rows]).all() and (E1[rows] > 0).all() and np.isfinite(U1[rows]).all() and (U1[rows] > 0).all()
    warn_file = os.path.splitext(out)[0] + '_WARNING.txt'
    if os.path.exists(warn_file):
        os.remove(warn_file)
    if k in warnings_out:
        with open(warn_file, 'w') as f:
            f.write(f'fism_obs {VERSION}  {os.path.basename(out)}\n\n' + '\n\n'.join(warnings_out[k]) + '\n')
        for w_ in warnings_out[k]:
            print(f'  WARNING {d0}:', w_)
    inferred = (~measured[None, :] & (g[rows] != 0)).mean()
    fe15 = (wl > 28.3) & (wl < 28.5)
    print(f'  wrote {out}  ({"flare window" if k in window_days else "background only"}; measured {measured.mean():.0%} '
          f'of bins, inferred {inferred:.0%}; Fe XV obs/FISM {np.exp(np.median(g[rows][:, fe15])):.2f})')
