"""ERA5 differential slant delay for positive-toward InSAR displacement."""
from datetime import datetime, timedelta
from pathlib import Path
import json

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import PchipInterpolator, RegularGridInterpolator

from viewer_insar import lonlat
from viewer_tops import project


def scene_hours(paths):
    """Midpoint UTC hours since 1900 from the first and last GPS packet grids."""
    times = []
    for path in paths:
        segments = json.loads(Path(path).with_suffix('.json').read_text())['segments']
        def start(s):
            return (s['first_packet_coarse_time']+s['first_packet_fine_time']/65536
                    +s.get('azimuth_start_offset_s',0))
        last = segments[-1]
        mid = (start(segments[0])+start(last)+(last['rows']-1)/last['azimuth_sampling_rate_hz'])/2
        gps = datetime(1980,1,6)+timedelta(seconds=mid)
        # GPS minus UTC was 16 s at Sentinel-1 launch.
        offset = 16 + (gps>=datetime(2015,7,1,0,0,17)) + (gps>=datetime(2017,1,1,0,0,18))
        times.append(((gps-datetime(1900,1,1)).total_seconds()-offset)/3600)
    return np.array(times)


def column_delay(p, geopotential, temperature, humidity, heights):
    """Hydrostatic and wet zenith delays in meters, using PyAPS constants."""
    rd,rv,g = 287.05,461.495,9.80665
    k1,k2,k3 = .776,.716,3750.
    z = geopotential/g
    # Integrate wet refractivity up to the 1 hPa surface. Interpolate log
    # pressure to avoid linear pressure bias over widely spaced levels.
    h = np.r_[np.arange(heights[0],z[-1],25.),z[-1]]
    logp = PchipInterpolator(z,np.log(p))(h)
    temp = PchipInterpolator(z,temperature)(h)
    q = np.maximum(0,PchipInterpolator(z,humidity)(h))
    vapor = np.exp(logp)*q/(rd/rv+(1-rd/rv)*q)
    refractivity = ((k2-k1*rd/rv)+k3/temp)*vapor/temp
    wet = -1.e-6*cumulative_trapezoid(refractivity[::-1],h[::-1],initial=0)[::-1]
    hydro = 1.e-6*k1*rd/g*np.exp(logp)
    return np.stack([np.interp(heights,h,a) for a in (hydro,wet)],axis=-1)


def zenith(fields, heights):
    p = fields['p'][::-1]*100.
    profiles = [fields[key][::-1].astype(float) for key in
                ('geopotential','temperature','specific_humidity')]
    shape = profiles[0].shape[1:]
    out = np.empty((*shape,len(heights),2),np.float32)
    for i,j in np.ndindex(shape):
        out[i,j] = column_delay(p,*(a[:,i,j] for a in profiles),heights)
    return out


def correction(package, paths, track, t, r, dem, progress=lambda f: None):
    """One-way B minus A atmospheric path, added to the measured toward LOS."""
    with np.load(package,allow_pickle=False) as d:
        if not np.allclose(d['hours'],scene_hours(paths),rtol=0,atol=1/3600):
            raise ValueError('ERA5 acquisition times do not match this ordered pair.')
        grid = RegularGridInterpolator((d['lat'],d['lon'],d['height']),d['delta'])
        geoid = RegularGridInterpolator((d['gy'],d['gx']),d['geoid'])
    delay = np.empty((len(t),len(r),2),np.float32)
    for rows,lon,lat,h,cosine in ground_blocks(track,t,r,dem,progress):
        altitude = h-geoid((lat,lon))
        delay[rows] = (grid((lat,lon,altitude))/cosine[:,None]).reshape(-1,len(r),2)
    return delay


def ground_blocks(track,t,r,dem,progress):
    """Terrain and vertical LOS projection on the native radar grid."""
    step = max(1,60000//len(r))
    for i in range(0,len(t),step):
        progress(i/len(t))
        time,slant = np.meshgrid(t[i:i+step],r*1000,indexing='ij')
        normal = project(track,None,time.ravel(),slant.ravel(),terrain=dem,ground=True)
        lon,lat = lonlat(normal)
        h = dem(normal)
        # Recover ellipsoid point and actual LOS incidence on the local vertical.
        axes = np.array([6378137.,6378137.,6356752.314245])
        xyz = normal*axes**2/np.linalg.norm(normal*axes,axis=1)[:,None]+h[:,None]*normal
        ray = track(time.ravel())-xyz
        cosine = np.sum(normal*ray,axis=1)/np.linalg.norm(ray,axis=1)
        if np.any(cosine<=0):
            raise ValueError('Invalid incidence angle.')
        yield slice(i,i+step),lon,lat,h,cosine


def corrected_los(los, delay, reference=None):
    total = delay.sum(axis=-1)
    corrected = los+total
    datum = np.nanmedian(corrected) if reference is None else corrected[reference]
    return corrected-datum


def prepare(paths, weather, geoid_path, output):
    """Package a regional CDS pressure-level NetCDF and WGS84 geoid subset."""
    import xarray as xr
    from osgeo import gdal

    hours = scene_hours(paths)
    height = np.arange(-500.,9001.,50.)
    delta = 0.
    with xr.open_dataset(weather) as ds:
        ds = ds.rename({key:value for key,value in
                        [('valid_time','time'),('pressure_level','level')] if key in ds.dims})
        ds = ds.sortby('level')
        if ds.level.size != 37 or ds.level.min()!=1 or ds.level.max()!=1000:
            raise ValueError('Select all 37 ERA5 pressure levels in hPa.')
        lon = (ds.longitude.values.astype(float)+180)%360-180
        order = np.argsort(lon)
        lat = ds.latitude.values
        for hour,sign in zip(hours,(-1,1)):
            for k in (int(hour),int(hour)+1):
                stamp = np.datetime64('1900-01-01T00')+np.timedelta64(k,'h')
                subset = ds.sel(time=stamp)
                fields = {'p':ds.level.values.astype(float)}
                for key,var in [('temperature','t'),('specific_humidity','q'),('geopotential','z')]:
                    fields[key] = subset[var].transpose('level','latitude','longitude').values[:,:,order]
                delta += sign*(1-abs(k-hour))*zenith(fields,height)
    ds = gdal.Open(str(geoid_path))
    x,dx,rx,y,ry,dy = ds.GetGeoTransform()
    if rx or ry or not ds.GetSpatialRef().IsGeographic():
        raise ValueError('Supply a north-up geographic geoid grid.')
    gx = x+dx*(np.arange(ds.RasterXSize)+.5)
    gy = y+dy*(np.arange(ds.RasterYSize)+.5)
    geoid = ds.GetRasterBand(1).ReadAsArray()
    if not np.isfinite(delta).all() or not np.isfinite(geoid).all():
        raise ValueError('Missing geoid or ERA5 values.')
    np.savez_compressed(output,lat=lat,lon=lon[order],height=height,delta=delta,
                        gx=gx,gy=gy,geoid=geoid,hours=hours)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=prepare.__doc__)
    parser.add_argument('paths',nargs=2,metavar='CF32')
    parser.add_argument('weather')
    parser.add_argument('geoid')
    parser.add_argument('output')
    args = parser.parse_args()
    prepare(args.paths,args.weather,args.geoid,args.output)
