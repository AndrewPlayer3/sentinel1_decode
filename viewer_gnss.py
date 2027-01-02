"""Compare geocoded relative LOS against NGL IGS20 daily station positions."""
from datetime import date, timedelta
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import time

import numpy as np

from viewer_downloads import EPOCH, fetch
from viewer_era5 import scene_hours
from viewer_geocode import radar_coordinates

CATALOG = 'https://geodesy.unr.edu/NGLStationPages/DataHoldings.txt'
SERIES = 'https://geodesy.unr.edu/gps_timeseries/IGS20/tenv3/IGS20/'
MJD = date(1858,11,17)


def cached(url, cache, report):
    cache.mkdir(parents=True,exist_ok=True)
    target = cache/url.split('/')[-1]
    if not target.exists() or time.time()-target.stat().st_mtime > 86400:
        with TemporaryDirectory(dir=cache) as folder:
            tmp = Path(folder)/target.name
            fetch(url,tmp,report)
            with tmp.open() as stream:
                if not stream.readline().startswith(('Sta ','site ')):
                    raise ValueError(f'Unexpected NGL response for {target.name}')
            tmp.replace(target)
    return target


def windows(paths):
    dates = [(EPOCH+timedelta(hours=h)).date() for h in scene_hours(paths)]
    days = min(6,abs((dates[1]-dates[0]).days))
    if days < 3:
        raise ValueError('Daily GNSS comparison requires acquisitions at least three days apart.')
    return [(d-timedelta(days=days//2),d+timedelta(days=days-1-days//2)) for d in dates]


def stations(catalog, periods, view):
    (west,east),(south,north) = view
    for line in catalog:
        fields = line.split()
        if len(fields)<10 or not re.fullmatch('[A-Z0-9]{4}',fields[0]):
            continue
        lat,lon = map(float,fields[1:3])
        lon = (lon+180)%360-180
        if west<=lon<=east and south<=lat<=north and all(
                fields[7]<=end.isoformat() and fields[8]>=start.isoformat() for start,end in periods):
            yield fields[0],lon,lat


def positions(lines,site,periods):
    groups = [{},{}]
    limits = [((start-MJD).days,(end-MJD).days) for start,end in periods]
    frames = set()
    for line in lines:
        row = line.split()
        if not row or row[0]!=site:
            continue
        day = int(row[3])
        for group,(lo,hi) in zip(groups,limits):
            if lo<=day<=hi:
                enu = [float(row[k])+float(row[k+1]) for k in (7,9,11)]
                values = enu+list(map(float,row[-3:]))
                if np.isfinite(values).all():
                    frames.add((float(row[6]),float(row[13])))
                    group[day] = values
    if min(map(len,groups))<3:
        raise ValueError('Fewer than three daily positions per window')
    if len(frames)!=1:
        raise ValueError('Antenna height or longitude reference changed')
    a,b = [np.median(list(g.values()),axis=0) for g in groups]
    return a[3:],b[:3]-a[:3],len(groups[0]),len(groups[1])


def cells(grid,layers,x,y,radius,threshold):
    # Count each native radar cell once, even when oversampled on the map.
    dx = (grid.lon-x)*111320*np.cos(np.radians(y))
    dy = (grid.lat-y)*111132
    ix,iy = np.flatnonzero(abs(dx)<=radius),np.flatnonzero(abs(dy)<=radius)
    inside = np.hypot(dx[ix],dy[iy,None])<=radius
    idx = np.unique(grid.indices[np.ix_(iy,ix)][inside])
    idx = idx[idx>=0]
    idx = idx[layers['Coherence'].ravel()[idx]>=threshold]
    for key,data in layers.items():
        if key.startswith('LOS'):
            idx = idx[np.isfinite(data.ravel()[idx])]
    return idx


def gather(paths,track,epoch,grid,layers,view,radius,threshold,cache,report):
    periods = windows(paths)
    cache = Path(cache)/'gnss'
    report('Checking Nevada Geodetic Laboratory stations…')
    with cached(CATALOG,cache,report).open() as stream:
        sites = [(site,x,y) for site,x,y in stations(stream,periods,view)
                 if len(cells(grid,layers,x,y,radius,threshold))>=5]
    rows,skipped = [],[]
    for i,(site,x,y) in enumerate(sites,1):
        report(f'GNSS • {site} • {i} of {len(sites)}')
        url = SERIES+site+'.tenv3'
        try:
            with cached(url,cache,report).open() as stream:
                (y,x,h),change,na,nb = positions(stream,site,periods)
            x = (x+180)%360-180
            idx = cells(grid,layers,x,y,radius,threshold)
            if len(idx)<5:
                raise ValueError('Fewer than five usable cells')
            t,_,unit = radar_coordinates(track,epoch,np.array([x]),np.array([y]),h)
            if not np.isfinite(t[0]) or not np.isfinite(unit).all():
                raise ValueError('No radar viewing geometry')
            row = dict(site=site,lon=x,lat=y,height_m=h,days_a=na,days_b=nb,cells=len(idx),
                       east_m=change[0],north_m=change[1],up_m=change[2],gnss_m=unit[0]@change,
                       radius_m=radius,min_coherence=threshold,source=url)
            for key,data in layers.items():
                if key.startswith('LOS'):
                    row['era5_m' if 'ERA5' in key else 'radar_m'] = np.median(data.ravel()[idx])
            rows.append(row)
        except InterruptedError:
            raise
        except (OSError,ValueError,IndexError) as exc:
            skipped.append(f'{site} • {exc}')
    return rows,skipped,periods


def compare(rows,refs,key):
    """Estimate only a constant datum, withholding each test station."""
    raw = np.array([row[key]-row['gnss_m'] for row in rows])
    ref = np.array([row['site'] in refs for row in rows],dtype=bool)
    if ref.any():
        offset = np.full(len(rows),np.median(raw[ref]))
    elif len(rows)>1:
        offset = np.array([np.median(np.delete(raw,i)) for i in range(len(rows))])
    else:
        offset = np.full(len(rows),np.nan)
    error = raw-offset
    test = error[~ref & np.isfinite(error)]
    return offset,error,np.sqrt(np.mean(test**2)) if len(test) else None
