"""Public ESA orbit and ARCO ERA5 downloads for the InSAR panel."""
from datetime import datetime, timedelta
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import re
from xml.etree.ElementTree import ParseError
from zipfile import BadZipFile

import numpy as np

from viewer_era5 import scene_hours, zenith
from viewer_insar import grid, lonlat, precise, project

ESA = 'https://step.esa.int/auxdata/orbits/Sentinel-1'
ARCO = 'https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3'
EPOCH = datetime(1900,1,1)


def fetch(url, path, report):
    import requests
    with requests.get(url,stream=True,timeout=(15,60)) as response:
        response.raise_for_status()
        with path.open('wb') as out:
            for block in response.iter_content(1024*1024):
                report(None)
                out.write(block)


def candidates(index, satellite, kind, stamp):
    pattern = rf'{satellite}_OPER_AUX_{kind}_OPOD_\d{{8}}T\d{{6}}_V\d{{8}}T\d{{6}}_\d{{8}}T\d{{6}}\.EOF\.zip'
    when = stamp.strftime('%Y%m%dT%H%M%S')
    for name in sorted(set(re.findall(pattern,index)),reverse=True):
        start,end = name.split('_V')[1].split('.')[0].split('_')
        if start <= when <= end:
            yield name


def orbit_pair(paths, cache, report):
    if len(paths)!=2:
        raise ValueError('Expected two acquisition paths.')
    return _orbit_files(paths,cache,report)


def focused_orbit(path, origin_ticks, cache, report):
    """Use the display's common time origin, including for interleaved swaths."""
    from viewer_insar import smooth
    info = json.loads(Path(path).with_suffix('.json').read_text())
    if not info.get('orbit'):
        raise ValueError('Missing Level-0 orbit metadata. Reprocess with Azimuth Compress to regenerate the sidecar.')
    epoch = origin_ticks/65536
    try:
        files,kind = _orbit_files([path],cache,report)
        return precise(files[0],info,epoch,kind),kind,files[0]
    except InterruptedError:
        raise
    except (ImportError,OSError,ValueError,ParseError,BadZipFile) as exc:
        model = 'Smoothed Level-0'
        # Older decoder builds truncated the attitude timestamp to half seconds
        # and assigned it to the following whole-second Sentinel-1 POD vector.
        orbit = info.get('orbit',{})
        times = np.asarray(orbit.get('gps_seconds',[]),float)
        if (not orbit.get('time_source') and times.size>=3 and np.all(times%1==.5)
                and np.median(np.diff(times))==1 and re.search(
                    r's1[a-d][_-]',str(info.get('source_file','')),re.I)):
            info = dict(info,orbit=dict(orbit,gps_seconds=times+.5))
            model += ' (legacy +0.5 s)'
        report(f'Using {model}…')
        return smooth(info,epoch),model,str(exc)


def _orbit_files(paths, cache, report):
    """Prefer POEORB and verify coverage and onboard agreement for every pass."""
    cache.mkdir(parents=True,exist_ok=True)
    indices = {}
    errors = []
    scenes = []
    for path,hour in zip(paths,scene_hours(paths)):
        info = json.loads(Path(path).with_suffix('.json').read_text())
        match = re.search(r'S1[A-D]',str(info.get('source_file','')).upper())
        seg = info['segments'][0]
        epoch = seg['first_packet_coarse_time']+seg['first_packet_fine_time']/65536
        scenes.append((EPOCH+timedelta(hours=hour),info,epoch,match[0] if match else None))

    def find(scene,kind):
        import requests
        stamp,info,epoch,sat = scene
        for satellite in ([sat] if sat else ['S1A','S1B','S1C','S1D']):
            report(f'Looking for {satellite} {kind} • {stamp:%Y-%m-%d}')
            cached = '\n'.join(p.name for p in cache.glob(f'{satellite}_OPER_AUX_{kind}_*.EOF.zip'))
            for name in candidates(cached,satellite,kind,stamp):
                try:
                    precise(cache/name,info,epoch,kind)
                    return str(cache/name)
                except (ValueError,ParseError,BadZipFile) as exc:
                    errors.append(str(exc))
            # ESA folders follow validity start, which may be in the previous month.
            dates = [stamp-timedelta(hours=12 if kind=='POEORB' else 1),stamp,stamp-timedelta(days=2)]
            for month in dict.fromkeys(d.strftime('%Y/%m') for d in dates):
                url = f'{ESA}/{kind}/{satellite}/{month}'
                try:
                    if url not in indices:
                        with TemporaryDirectory(dir=cache) as tmp:
                            index = Path(tmp)/'index'
                            fetch(url+'/',index,report)
                            indices[url] = index.read_text()
                except requests.RequestException as exc:
                    errors.append(str(exc))
                    continue
                for name in candidates(indices[url],satellite,kind,stamp):
                    target = cache/name
                    try:
                        report(f'Downloading {satellite} {kind} • {stamp:%Y-%m-%d}')
                        with TemporaryDirectory(dir=cache) as tmp:
                            local = Path(tmp)/name
                            fetch(url+'/'+name,local,report)
                            precise(local,info,epoch,kind)
                            local.replace(target)
                        return str(target)
                    except (requests.RequestException,ValueError,ParseError,BadZipFile) as exc:
                        errors.append(str(exc))
        return None

    for kind in ('POEORB','RESORB'):
        files = []
        for scene in scenes:
            path = find(scene,kind)
            if not path:
                break
            files.append(path)
        if len(files)==len(paths):
            return files,kind
    reason = errors[-1] if errors else 'No matching validity interval.'
    raise ValueError(f'No verified ESA orbit coverage. {reason} Try smoothed onboard or manual files.')


def bounds(primary, segments):
    points = np.vstack([project(primary,None,*grid(s,5,9),ground=True) for s in segments])
    lon,lat = lonlat(points)
    if np.ptp(lon)>180:
        raise ValueError('Automatic downloads do not support antimeridian crossings.')
    return (int(np.floor(lon.min()))-1,max(-90,int(np.floor(lat.min()))-1),
            int(np.ceil(lon.max()))+1,min(90,int(np.ceil(lat.max()))+1))


def read_chunk(folder, metadata, key, chunk, report, region=None):
    """ARCO chunks contain one global field. Keep only the scene subset."""
    from osgeo import gdal
    root = folder/key
    root.mkdir(exist_ok=True)
    spec = metadata[key+'/.zarray']
    (root/'.zarray').write_text(json.dumps(spec))
    path = root/chunk
    fetch(f'{ARCO}/{key}/{chunk}',path,report)
    ds = gdal.OpenEx(str(root),gdal.OF_MULTIDIM_RASTER)
    if ds is None:
        raise ValueError('ERA5 requires GDAL with Zarr and Blosc support.')
    group = ds.GetRootGroup()
    array = group.OpenMDArray(group.GetMDArrayNames()[0])
    if region is None:
        return array.ReadAsArray()
    y,x = region
    # Longitude wraps at Greenwich in the archive.
    pieces = []
    for part in np.split(x,np.flatnonzero(np.diff(x)!=1)+1):
        data = array.ReadAsArray([int(chunk.split('.')[0]),0,int(y[0]),int(part[0])],
                                 [1,37,len(y),len(part)])
        if data is None or not np.isfinite(data).all():
            raise ValueError(f'Incomplete ERA5 {key} field for this acquisition.')
        pieces.append(data[0])
    return np.concatenate(pieces,axis=2)


def weather_pair(paths, extent, cache, report):
    """Create a pair package compatible with the manual ERA5 loader."""
    from osgeo import gdal
    from hyp3lib.dem import GEOID
    cache.mkdir(parents=True,exist_ok=True)
    hours = scene_hours(paths)
    tag = '_'.join(map(str,extent))
    output = cache/f'era5_{hours[0]:.7f}_{hours[1]:.7f}_{tag}.npz'
    if output.exists():
        return output
    with TemporaryDirectory(dir=cache) as tmp:
        folder = Path(tmp)
        report('Checking ARCO ERA5 coverage…')
        fetch(ARCO+'/.zmetadata',folder/'metadata',report)
        meta = json.loads((folder/'metadata').read_text())['metadata']
        stop = meta['.zattrs']['valid_time_stop']
        if EPOCH+timedelta(hours=int(max(hours))+1) >= datetime.fromisoformat(stop)+timedelta(days=1):
            raise ValueError(f'Final ERA5 is available through {stop}. Try later or load a local file.')
        lat,lon,p = [read_chunk(folder,meta,key,'0',report) for key in ('latitude','longitude','level')]
        lon = (lon.astype(float)+180)%360-180
        west,south,east,north = extent
        y = np.flatnonzero((lat>=south)&(lat<=north))
        x = np.flatnonzero((lon>=west)&(lon<=east))
        x = x[np.argsort(lon[x])]
        height = np.arange(-500.,9001.,50.)
        delta = 0.
        for hour,sign in zip(hours,(-1,1)):
            for k in (int(hour),int(hour)+1):
                stamp = EPOCH+timedelta(hours=k)
                subset = cache/f'era5_{k}_{tag}.npz'
                if not subset.exists():
                    fields = {'p':p}
                    for key in ('temperature','specific_humidity','geopotential'):
                        report(f'ERA5 • {stamp:%Y-%m-%d %H:%M} UTC • {key}')
                        chunk = f'{k}.0.0.0'
                        fields[key] = read_chunk(folder,meta,key,chunk,report,(y,x))
                        (folder/key/chunk).unlink()
                    np.savez(folder/subset.name,**fields)
                    (folder/subset.name).replace(subset)
                report(f'Integrating ERA5 delays • {stamp:%Y-%m-%d %H:%M} UTC')
                with np.load(subset) as fields:
                    delta += sign*(1-abs(k-hour))*zenith(fields,height)
        report('Preparing EGM2008 geoid…')
        ds = gdal.Warp('',GEOID,format='MEM',outputBounds=extent)
        if ds is None:
            raise ValueError('Could not retrieve the EGM2008 geoid.')
        geoid = ds.ReadAsArray()
        left,dx,_,top,_,dy = ds.GetGeoTransform()
        gx = left+dx*(np.arange(ds.RasterXSize)+.5)
        gy = top+dy*(np.arange(ds.RasterYSize)+.5)
        if not np.isfinite(delta).all() or not np.isfinite(geoid).all():
            raise ValueError('Incomplete ERA5 or geoid coverage.')
        np.savez_compressed(folder/output.name,lat=lat[y],lon=lon[x],height=height,
                            delta=delta,gx=gx,gy=gy,geoid=geoid,hours=hours)
        return (folder/output.name).replace(output)
