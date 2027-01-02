"""Spatial adjustment of ERA5 using differential NGL zenith total delays."""
from datetime import timedelta
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile, BadZipFile

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial.distance import cdist

from viewer_downloads import EPOCH,fetch
from viewer_era5 import ground_blocks,scene_hours
from viewer_insar import open_dem


def zenith_at(text,site,stamp):
    """Interpolate bracketing five-minute SINEX TROTOT values from mm to m."""
    prefix = stamp.strftime('%y:%j:')
    samples = {}
    for line in text.splitlines():
        row = line.split()
        if len(row)>=4 and row[0]==site and row[1].startswith(prefix):
            delay = float(row[2])/1000
            if 0 < delay < 4 and 0 < float(row[3]) < 100:
                samples[int(row[1].split(':')[-1])] = delay
    seconds = (stamp-stamp.replace(hour=0,minute=0,second=0,microsecond=0)).total_seconds()
    times = sorted(samples)
    if times and times[0]<=seconds<=times[-1]:
        i = np.searchsorted(times,seconds)
        if times[i]==seconds or times[i]-times[i-1]<=300:
            return float(np.interp(seconds,times,[samples[t] for t in times]))
    raise ValueError(f'No bracketing delays for {site} at {stamp}')


def observation(site,stamp,cache,report):
    name = f'{site}.{stamp.year}.trop.zip'
    member = f'{site}.{stamp:%Y.%j}.trop.gz'
    target = cache/member
    if not target.exists():
        with TemporaryDirectory(dir=cache) as tmp:
            archive = Path(tmp)/name
            fetch(f'https://geodesy.unr.edu/gps_timeseries/IGS20/trop/{site}/{name}',archive,report)
            with ZipFile(archive) as z:
                # Cache available days individually so a partial year can grow.
                for entry in z.namelist():
                    if entry.startswith(f'{site}.{stamp.year}.') and entry.endswith('.trop.gz') and Path(entry).name==entry:
                        local = Path(tmp)/entry
                        local.write_bytes(z.read(entry))
                        local.replace(cache/entry)
    with gzip.open(target,'rt') as stream:
        return zenith_at(stream.read(),site,stamp)


def coordinates(lon,lat):
    x,y = np.radians(lon),np.radians(lat)
    return 6371*np.column_stack((np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)))


def fit_field(lon,lat,residual):
    """Regularized Gaussian interpolation, reverting to ERA5 far from receivers."""
    points = coordinates(lon,lat)
    def kernel(x):
        return np.exp(-cdist(x,points,'sqeuclidean')/(2*25**2))
    weights = np.linalg.solve(kernel(points)+.25*np.eye(len(points)),residual)
    return lambda x,y: kernel(coordinates(x,y))@weights


def combined(paths,package,track,t,r,dem_path,sites,cache,report):
    hours = scene_hours(paths)
    dates = [EPOCH+timedelta(hours=h) for h in hours]
    cache = Path(cache)/'trop'
    cache.mkdir(parents=True,exist_ok=True)
    with np.load(package) as d:
        if not np.allclose(hours,d['hours'],atol=1/3600,rtol=0):
            raise ValueError('ERA5 dates do not match this pair.')
        era = RegularGridInterpolator((d['lat'],d['lon'],d['height']),d['delta'])
        geoid = RegularGridInterpolator((d['gy'],d['gx']),d['geoid'])
    samples,skipped = {},[]
    for i,(site,x,y,h) in enumerate(sites,1):
        report(f'NGL atmospheric delays • {site} • {i} of {len(sites)}')
        try:
            a,b = [observation(site,date,cache,report) for date in dates]
            altitude = h-geoid((y,x))
            samples[site] = (x,y,float(b-a-era((y,x,altitude)).sum()))
        except InterruptedError:
            raise
        except (BadZipFile,OSError,ValueError,EOFError) as exc:
            skipped.append(f'{site} • {exc}')
    if len(samples)<3:
        raise ValueError('At least three Fit stations need delays at both passes.\n'+'\n'.join(skipped[:5]))
    predict = fit_field(*np.array(list(samples.values())).T)
    adjustment = np.empty((len(t),len(r)),np.float32)
    def progress(f):
        report(f'Projecting GNSS delay adjustment • {f:.0%}')
    for rows,lon,lat,_,cosine in ground_blocks(track,t,r,open_dem(dem_path),progress):
        adjustment[rows] = (predict(lon,lat)/cosine).reshape(-1,len(r))
    if not np.isfinite(adjustment).all():
        raise ValueError('Incomplete GNSS adjustment.')
    return adjustment,samples,skipped
