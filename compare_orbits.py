"""Compare InSAR flattening models using identical registered complex samples."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np

from viewer import read_grid
from viewer_insar import interferogram, open_dem, orbits
from viewer_registration import register


def compare(paths, files, dem, kind='POEORB'):
    grids = [read_grid(p) for p in paths]
    models = [orbits(paths, grids[0][2], f, kind) for f in (None, files)]
    aligned, segments, matches, rejected = register(
        paths[0], grids[0], paths[1], grids[1],
        lambda _, msg: print(msg, file=sys.stderr))
    if not matches[0].orbit_assisted:
        raise ValueError('Select two repeat-pass IW swaths.')
    for msg in rejected:
        print(msg, file=sys.stderr)
    reference = np.memmap(paths[0], 'complex64', 'r', shape=grids[0][1])
    for s in segments:
        sl = np.s_[s.row:s.row+s.rows, s.col:s.col+s.cols]
        a,b = [interferogram(reference[sl], aligned[sl], s, model, dem)[2] for model in models]
        valid = np.isfinite(a) & np.isfinite(b)
        use = valid & (abs(a) >= .3) & (abs(b) >= .3)
        z = b[use]*a[use].conj()
        avg = z.sum()
        yield (s.swath, s.index, valid.sum(), np.median(abs(a[valid])), np.median(abs(b[valid])),
               use.sum(), np.angle(avg, deg=True) if use.any() else np.nan,
               abs(avg)/abs(z).sum() if use.any() else np.nan)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pair', nargs=2, type=Path, required=True, action='append',
                        metavar=('REFERENCE','SECONDARY'))
    group = parser.add_mutually_exclusive_group(required=True)
    for option in ('--poeorb','--resorb'):
        group.add_argument(option, nargs=2, type=Path, metavar=('EOF_A','EOF_B'))
    parser.add_argument('--dem', type=Path)
    args = parser.parse_args()
    dem = open_dem(args.dem) if args.dem else None
    model = "precise" if args.poeorb else "restituted"
    out = csv.writer(sys.stdout)
    out.writerow(('swath','burst','valid','median_smooth','median_'+model,'phase_cells',
                  model+'_minus_smooth_deg','phase_concentration'))
    for paths in args.pair:
        out.writerows(compare(paths,args.poeorb or args.resorb,dem,
                              "POEORB" if args.poeorb else "RESORB"))


if __name__ == '__main__':
    main()
