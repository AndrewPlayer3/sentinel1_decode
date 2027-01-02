"""Repeat-pass radar-coordinate interferometry on registered CF32 pairs."""
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
from scipy.interpolate import CubicHermiteSpline, RectBivariateSpline
from scipy.ndimage import map_coordinates

from viewer_tops import orbit, project


def smooth(info, epoch):
    """Integrate a cubic ECEF velocity fit anchored at the mean measured position."""
    o = orbit(info, epoch)
    t = o.x
    u = t-t.mean()
    degree = min(3, len(t)-1)
    v = np.polyfit(u, o(t, 1), degree)
    c = np.vstack([v/np.arange(degree+1, 0, -1)[:, None], np.zeros(3)])
    x = np.vander(u, degree+2) @ c
    return CubicHermiteSpline(t, x+(o(t)-x).mean(axis=0), np.vander(u, degree+1) @ v)


def precise(path, info, epoch):
    """Read an Earth Explorer POEORB in GPS seconds relative to this acquisition."""
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as archive:
            name, = [n for n in archive.namelist() if n.upper().endswith('.EOF')]
            root = ET.fromstring(archive.read(name))
    else:
        root = ET.parse(path).getroot()
    for el in root.iter():
        el.tag = el.tag.split('}')[-1]
    if root.findtext('.//File_Type') != 'AUX_POEORB' or root.findtext('.//Ref_Frame') != 'EARTH_FIXED':
        raise ValueError('Expected Earth-fixed AUX_POEORB data.')
    gps = datetime(1980, 1, 6)
    rows = []
    for osv in root.iter('OSV'):
        tai = datetime.fromisoformat(osv.findtext('TAI').split('=')[-1])
        rows.append([(tai-gps).total_seconds()-19-epoch] +
                    [float(osv.findtext(k)) for k in ('X','Y','Z','VX','VY','VZ')])
    data = np.asarray(rows)
    if len(rows)<2 or not np.isfinite(data).all() or np.any(np.diff(data[:,0]) > 15):
        raise ValueError('Incomplete precise orbit vectors.')
    # Restrict the knot search to this pass, even for a day-long orbit file.
    onboard = orbit(info, epoch)
    t = onboard.x
    if data[0,0] > t[0] or data[-1,0] < t[-1]:
        raise ValueError(f'{Path(path).name} does not cover this acquisition.')
    data = data[(data[:,0] >= t[0]-60) & (data[:,0] <= t[-1]+60)]
    o = CubicHermiteSpline(data[:,0], data[:,1:4], data[:,4:], extrapolate=False)
    if np.max(np.linalg.norm(o(t)-onboard(t), axis=1)) > 500:
        raise ValueError('Precise orbit disagrees with onboard track. Check satellite and date.')
    return o


def lonlat(normal):
    x,y,z = normal.T
    return np.degrees(np.arctan2(y,x)), np.degrees(np.arctan2(z,np.hypot(x,y)))


def grid(seg, ny, nx):
    y,x = np.meshgrid(np.linspace(0,seg.rows-1,ny), np.linspace(0,seg.cols-1,nx), indexing='ij')
    return seg.azimuth.start+y.ravel()*seg.azimuth.step, 1000*(seg.slant.start+x.ravel()*seg.slant.step)


def download_dem(path, primary, segments):
    from osgeo import ogr
    from hyp3lib.dem import prepare_dem_geotiff
    points = np.vstack([project(primary,None,*grid(s,5,9),ground=True) for s in segments])
    lon,lat = lonlat(points)
    if np.ptp(lon)>180:
        raise ValueError('Automatic DEM does not support antimeridian crossings.')
    ring = ogr.Geometry(ogr.wkbLinearRing)
    for x,y in [(0,0),(1,0),(1,1),(0,1),(0,0)]:
        ring.AddPoint_2D(float((lon.min(),lon.max())[x]),float((lat.min(),lat.max())[y]))
    poly = ogr.Geometry(ogr.wkbPolygon)
    poly.AddGeometry(ring)
    # Leave a previous DEM intact if the mosaic or geoid conversion fails.
    path = Path(path)
    with TemporaryDirectory(dir=path.parent) as tmp:
        mosaic = prepare_dem_geotiff(Path(tmp)/'terrain.tif', poly, 4326, 1/3600,
                                     buffer_size_in_degrees=.15, height_above_ellipsoid=True)
        return mosaic.replace(path)


def open_dem(path):
    from osgeo import gdal, osr
    ds = gdal.Open(str(path))
    if ds is None:
        raise ValueError('Unable to open DEM.')
    ref = osr.SpatialReference()
    ref.ImportFromEPSG(4326)
    srs = ds.GetSpatialRef()
    if not srs or not srs.IsGeographic() or not srs.IsSameGeogCS(ref):
        raise ValueError('Use an EPSG:4326 DEM with WGS84 ellipsoidal heights in meters.')
    inv = gdal.InvGeoTransform(ds.GetGeoTransform())
    band = ds.GetRasterBand(1)
    heights = band.ReadAsArray().astype('f4')
    missing = band.GetNoDataValue()
    if missing is not None:
        heights[heights == missing] = np.nan

    def lookup(normal):
        lon,lat = lonlat(normal)
        x = inv[0]+inv[1]*lon+inv[2]*lat-.5
        y = inv[3]+inv[4]*lon+inv[5]*lat-.5
        z = map_coordinates(heights,[y,x],order=1,cval=np.nan)
        if not np.isfinite(z).all():
            raise ValueError('DEM coverage is incomplete. Include a buffer around the swath.')
        return z
    return lookup


def orbits(paths, segments, files=None):
    import json
    info = [json.loads(Path(path).with_suffix('.json').read_text()) for path in paths]
    epochs = [segments[0].origin_ticks/65536]
    g = info[1]['segments'][0]
    epochs.append(g['first_packet_coarse_time']+g['first_packet_fine_time']/65536)
    tracks = [precise(files[i],meta,epochs[i]) if files else smooth(meta,epochs[i])
              for i,meta in enumerate(info)]
    return (*tracks, float(info[0]['radar_frequency_hz']))


def phase_grid(tracks, time, km, dem=None):
    a,b,f = tracks
    t,r = np.meshgrid(time,km*1000,indexing='ij')
    if not np.isfinite(a(t[:,0])).all():
        raise ValueError('Reference orbit does not cover the entire grid.')
    _,d = project(a,b,t.ravel(),r.ravel(),terrain=dem)
    return (d.reshape(t.shape)-r)*(4*np.pi*f/299792458)


def interferogram(a,b,seg,tracks,dem=None,progress=lambda row: None):
    """Remove predicted phase before pooling nonoverlapping 5 by 25 cells."""
    ny,nx = seg.rows//5,seg.cols//25
    if min(ny,nx)<2 or a.shape != b.shape or a.shape != (seg.rows,seg.cols):
        raise ValueError('Expected matching registered burst grids of at least 10 × 50.')
    rows = np.arange(ny*5)
    cols = np.arange(nx*25)
    time = seg.azimuth.start+seg.azimuth.step*rows
    km = seg.slant.start+seg.slant.step*cols
    ty = np.linspace(time[0],time[-1],ny if dem else 41)
    rx = np.linspace(km[0],km[-1],nx if dem else 41)
    phase = phase_grid(tracks,ty,rx,dem)
    invalid = ~np.isfinite(phase)
    if invalid.any():
        from scipy.ndimage import distance_transform_edt
        if invalid.all():
            raise ValueError('Unable to intersect the DEM.')
        phase = phase[tuple(distance_transform_edt(invalid,return_distances=False,return_indices=True))]
    spline = RectBivariateSpline(ty,rx,phase,kx=1,ky=1) if dem else RectBivariateSpline(ty,rx,phase)
    def pool(z):
        return z.reshape(len(z)//5,5,nx,25).sum((1,3))
    out = np.empty((ny,nx),np.complex64)
    for k in range(0,ny,8):
        progress(5*k)
        sl = np.s_[5*k:min(5*k+40,ny*5),:nx*25]
        x,y = a[sl].astype(complex),b[sl].astype(complex)
        norm = np.sqrt(pool(abs(x)**2)*pool(abs(y)**2))
        cross = pool(x*y.conj()*np.exp(-1j*spline(time[sl[0]],km)))
        out[k:k+8] = cross/np.where(norm>0,norm,np.nan)
    if dem:
        out[invalid] = np.nan
    return time[2::5],km[12::25],out
