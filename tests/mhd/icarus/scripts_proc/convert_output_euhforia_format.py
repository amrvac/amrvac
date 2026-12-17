"""Convert Icarus particle csv files to the EUHFORIA-style .dsv format.

Usage, either as before:
    python convert_output_euhforia_format.py relaxation 10 0 2015-06-25T01:04:00
or with the par file of the run (magnetogram_time, relaxation, cme_insertion and
base_filename are read from it; arguments you do give override the par file):
    python convert_output_euhforia_format.py relaxation --par ../test_icarus.par
    python convert_output_euhforia_format.py relaxation --par ../test_icarus.par --mapping ../run.log

Which particles are converted:
  --mapping FILE given: all particles (spacecraft, clouds, virtual points). FILE holds the
      "Particle mapping (id, kind, owner, shell, member)" table that mod_usr prints at start-up
      (saved stdout, or the table pasted).
  no --mapping: only the spacecraft. They are found from
      <base_filename>_particle_mapping.txt next to the particle files, if mod_usr writes it, or
      else from the magnetogram date, with the same date ranges as find_trajectory_file in
      mod_usr.t. By default particle 1, 2, ... are the spacecraft that exist, in the order
      earth, mars, mercury, venus, sta, stb, psp, SolO, bepi, juno (packed numbering);
      use --numbering fixed for the mod_usr version where particle n is spacecraft n.

Output, next to the particle files:
    <base>_Earth.dsv                     spacecraft (same name as before)
    <base>_Earth_cloud_s1_m03.dsv        cloud around Earth, shell 1, member 3
    <base>_VP2.dsv, <base>_VP2_cloud_s1_m03.dsv   virtual points and their clouds
The columns are unchanged.
"""
import argparse
import csv
import glob
import os
import re
import sys
from datetime import datetime, timedelta

import numpy as np
import scipy.constants

DEFAULT_PATTERN = '../test_dec7/icarus_virt_particle_*.csv'

##### Constants used in the script (unchanged)
au_in_solar_radius = 215.032
omega = 2.865e-6          # rotation rate of the simulation frame [rad/s]
m_p = scipy.constants.proton_mass
au_m = 1.496e+11

# spacecraft names as printed by mod_usr -> names used in the output files
SC_NAMES = {'earth': 'Earth', 'mars': 'Mars', 'mercury': 'Mercury', 'venus': 'Venus',
            'sta': 'STA', 'stb': 'STB', 'psp': 'PSP', 'SolO': 'SolO', 'bepi': 'Bepi',
            'juno': 'Juno'}

# first begin date and last end date of the trajectory files, as in find_trajectory_file (mod_usr.t)
SC_DATE_RANGE = [((1975, 1), (2034, 12))] * 4 + [
    ((2006, 10), (2030, 10)),   # sta
    ((2006, 10), (2016, 9)),    # stb
    ((2018, 8), (2025, 8)),     # psp
    ((2020, 2), (2030, 11)),    # SolO
    ((2018, 10), (2025, 11)),   # bepi
    ((2011, 8), (2019, 6)),     # juno
]

OLD_ORDER = ['Earth', 'Mars', 'Mercury', 'Venus', 'STA', 'STB', 'PSP', 'SolO', 'Bepi', 'Juno']

MAP_LINE = re.compile(r'^\s*(\d+)\s+(spacecraft|sc cloud|vir point|vp cloud)\s+(\S+)\s+(\d+)\s+(\d+)\s*$')
PART_FILE = re.compile(r'^(.*)_particle_?(\d+)\.csv$')


def read_mapping(path, spacecraft_only=False):
    """{particle id: output suffix} from the start-up table printed by mod_usr."""
    mapping = {}
    with open(path) as f:
        for line in f:
            m = MAP_LINE.match(line.rstrip('\n'))
            if not m:
                continue
            pid, kind, owner, shell, member = m.groups()
            pid, shell, member = int(pid), int(shell), int(member)
            if spacecraft_only and kind != 'spacecraft':
                continue
            if kind in ('spacecraft', 'sc cloud'):
                name = SC_NAMES.get(owner, owner)
            else:
                name = 'VP' + owner
            if kind in ('sc cloud', 'vp cloud'):
                name += f'_cloud_s{shell}_m{member:02d}'
            mapping[pid] = name
    if not mapping:
        sys.exit(f'No particle mapping table found in {path}')
    return mapping


def read_par(path):
    """{(list, key): value} from a Fortran namelist par file (strings unquoted)."""
    values, group = {}, None
    with open(path) as f:
        for raw in f:
            line = raw.split('!', 1)[0].strip()
            if not line:
                continue
            if line.startswith('&'):
                group = line[1:].split()[0].lower()
                line = line[len(group) + 1:].strip()
            if line.startswith('/'):
                group = None
                continue
            for key, val in re.findall(r"(\w+)\s*=\s*('[^']*'|\"[^\"]*\"|[^,\s]+)", line):
                values[(group, key.lower())] = val.strip('\'"')
    return values


def par_value(par, group, key, default=None):
    return par.get((group, key), default)


def spacecraft_present(when):
    """Spacecraft numbers (1..10) that mod_usr uses for this magnetogram date: the same test
    as the outer if in find_trajectory_file (the Fortran operator order kept as it is)."""
    y, m = when.year, when.month
    present = []
    for sid, ((fy, fm), (ly, lm)) in enumerate(SC_DATE_RANGE, start=1):
        after_start = (y > fy and not (y == fy + 1 and m == 1 and fm == 12)) or (y == fy and m > fm + 1)
        before_end = (y < ly and not (y == ly - 1 and m == 12 and fm == 1)) or (y == ly and m < lm - 1)
        if after_start and before_end:
            present.append(sid)
    return present


def spacecraft_mapping(when, numbering):
    """{particle id: name} for the spacecraft only, from the magnetogram date."""
    present = spacecraft_present(when)
    if numbering == 'fixed':
        return {sid: OLD_ORDER[sid - 1] for sid in present}
    return {i: OLD_ORDER[sid - 1] for i, sid in enumerate(present, start=1)}


def get_v_lon(r, v_lon, clt):
    """Rotating-frame v_phi [km/s] -> inertial, r in m."""
    return v_lon + r * np.sin(clt) * omega / 1000


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('readout_start', choices=['forecast', 'cme_insertion', 'relaxation'])
    ap.add_argument('relaxation', type=float, nargs='?', help='days (default: from --par)')
    ap.add_argument('cme_insertion', type=int, nargs='?', help='days (default: from --par)')
    ap.add_argument('magnetogram_time', nargs='?', help='e.g. 2015-06-25T01:04:00 (default: from --par)')
    ap.add_argument('--par', help='par file of the run')
    ap.add_argument('--mapping', help='file with the particle mapping table (run stdout)')
    ap.add_argument('--numbering', choices=['packed', 'fixed'], default='packed',
                    help='without --mapping: particle numbering of the mod_usr version (default packed)')
    ap.add_argument('--pattern', help=f'glob for the particle csv files (default: from --par, else {DEFAULT_PATTERN})')
    args = ap.parse_args()

    if args.par and not os.path.isfile(args.par):
        sys.exit(f'par file not found: {args.par}')
    par = read_par(args.par) if args.par else {}
    par_dir = os.path.dirname(os.path.abspath(args.par)) if args.par else ''

    relaxation = args.relaxation
    if relaxation is None:
        relaxation = float(par_value(par, 'icarus_list', 'relaxation', 'nan'))
    cme_insertion = args.cme_insertion
    if cme_insertion is None:
        cme_insertion = int(par_value(par, 'icarus_list', 'cme_insertion', '0'))
        if int(par_value(par, 'icarus_list', 'num_cmes', '0')) == 0:
            cme_insertion = 0                       # as in mod_usr: no CMEs -> no insertion phase
    mtime = args.magnetogram_time or par_value(par, 'icarus_list', 'magnetogram_time')
    if mtime is None or np.isnan(relaxation):
        sys.exit('Give relaxation, cme_insertion and magnetogram_time, or --par with an &icarus_list.')
    # same digits as mod_usr reads: YYYY?MM?DD?hh?mm?ss with any separators
    digits = [int(x) for x in re.findall(r'\d+', mtime)][:6]
    magnetogram_timestamp = datetime(*digits)

    pattern = args.pattern
    base_from_par = par_value(par, 'filelist', 'base_filename')
    if pattern is None:
        pattern = (os.path.join(par_dir, base_from_par + '_particle*.csv') if base_from_par
                   else DEFAULT_PATTERN)

    if args.readout_start == 'forecast':
        save_from_hrs = (relaxation + cme_insertion) * 24.0
    elif args.readout_start == 'cme_insertion':
        save_from_hrs = relaxation * 24.0
    else:
        save_from_hrs = 0.0

    # simulation time 0 corresponds to this date
    start_date = magnetogram_timestamp - timedelta(days=(relaxation + cme_insertion))

    files = sorted(glob.glob(pattern))
    if not files:
        sys.exit(f'No particle files match {pattern}')
    ids = sorted(int(m.group(2)) for m in map(PART_FILE.match, files) if m)

    map_auto = PART_FILE.match(files[0]).group(1) + '_particle_mapping.txt'
    if args.mapping:
        mapping, map_src = read_mapping(args.mapping), args.mapping
    elif os.path.isfile(map_auto):
        mapping = read_mapping(map_auto, spacecraft_only=True)
        map_src = f'{map_auto} (spacecraft only)'
    else:
        mapping = spacecraft_mapping(magnetogram_timestamp, args.numbering)
        map_src = f'spacecraft from the magnetogram date, {args.numbering} numbering (spacecraft only)'
    if not args.mapping:
        print('spacecraft: ' + ', '.join(f'{pid} = {name}' for pid, name in sorted(mapping.items())))

    print(f'magnetogram time {magnetogram_timestamp:%Y-%m-%dT%H:%M:%S}, relaxation {relaxation:g} d, '
          f'cme_insertion {cme_insertion} d, start {start_date:%Y-%m-%dT%H:%M:%S}')
    print(f'{len(files)} particle files ({pattern}), mapping: {map_src}')

    n_written, n_skipped, file_path = 0, 0, ''
    for data in files:
        m = PART_FILE.match(data)
        if not m:
            print(f'skipped (name not understood): {data}')
            continue
        base, pid = m.group(1), int(m.group(2))
        if pid not in mapping:
            n_skipped += 1
            continue

        with open(data, 'r') as csv_file:
            rows = list(csv.DictReader(csv_file, skipinitialspace=True))
        if not rows:
            print(f'skipped (empty): {data}')
            continue

        t = np.array([float(c['time']) for c in rows])                       # hours
        r = np.array([float(c['x1']) for c in rows]) / au_in_solar_radius    # AU
        clt = np.array([float(c['x2']) for c in rows])
        lon = np.array([float(c['x3']) for c in rows])
        n = np.array([float(c['rho']) for c in rows]) / ((10**6) * 0.5 * m_p)
        p = np.array([float(c['p']) for c in rows])
        vr = np.array([float(c['v1']) for c in rows])
        vclt = np.array([float(c['v2']) for c in rows])
        vlon = np.array([float(c['v3']) for c in rows])
        br = np.array([float(c['b1']) for c in rows])
        bclt = np.array([float(c['b2']) for c in rows])
        blon = np.array([float(c['b3']) for c in rows])

        vlon_heeq = get_v_lon(r * au_m, vlon, clt)

        # date of every sample from its own simulation time
        dates = [(start_date + timedelta(hours=float(tk))).strftime('%Y-%m-%dT%H:%M:%S') for tk in t]

        i0 = int(np.argmax(t >= save_from_hrs)) if np.any(t >= save_from_hrs) else len(t)

        file_path = f'{base}_{mapping[pid]}.dsv'
        with open(file_path, 'w') as f:
            f.write('date r[AU] clt[rad] lon[rad] n[1/cm^3] P[Pa] vr[km/s] vclt[km/s] vlon[km/s] Br[nT] Bclt[nT] Blon[nT]' + '\n')
            for k in range(i0, len(t)):
                row = (dates[k], r[k], clt[k], lon[k], n[k], p[k], vr[k], vclt[k], vlon_heeq[k],
                       br[k], bclt[k], blon[k])
                f.write(' '.join(str(e) for e in row) + '\n')
        n_written += 1

    print(f'{n_written} files written' + (f', e.g. {os.path.basename(file_path)}' if file_path else ''))
    if n_skipped:
        print(f'{n_skipped} particle files not converted (clouds or virtual points'
              + ('' if args.mapping else '; pass --mapping to convert them') + ')')
    missing = sorted(set(mapping) - set(ids))
    if missing:
        print('no particle file for: ' + ', '.join(f'{pid} = {mapping[pid]}' for pid in missing)
              + ' (e.g. outside the domain, so AMRVAC never created it)')


if __name__ == '__main__':
    main()