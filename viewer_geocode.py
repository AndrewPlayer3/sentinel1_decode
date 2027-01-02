"""Inverse range-Doppler geocoding on a WGS84 latitude/longitude grid."""
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from viewer_insar import lonlat
from viewer_tops import project
from viewer_unwrap import displacement, mosaic


def enu_basis(lon, lat):
    """Rows of the ECEF to local east, north, up rotation at each site."""
    lam, phi = np.radians(lon), np.radians(lat)
    east = np.column_stack((-np.sin(lam), np.cos(lam), np.zeros_like(lam)))
    up = np.column_stack((np.cos(phi)*np.cos(lam), np.cos(phi)*np.sin(lam), np.sin(phi)))
    return np.stack((east, np.cross(up, east), up), axis=1)


def radar_coordinates(track, epoch, lon, lat, height):
    """Return zero-Doppler seconds, slant km and ENU unit vectors toward sensor."""
    basis = enu_basis(lon, lat)
    up = basis[:,2]
    axes = np.array([6378137.,6378137.,6356752.314245])
    surface = up*axes**2/np.linalg.norm(up*axes,axis=1)[:,None]
    target = surface + np.broadcast_to(height,len(up))[:,None]*up
    t = np.full(len(up), epoch, dtype=float)
    for _ in range(5):
        d = track(t)-target
        v = track(t,1)
        correction = np.sum(d*v,axis=1)/np.sum(v*v+d*track(t,2),axis=1)
        t -= correction
        if np.max(abs(correction)) < 1e-8:
            break
    d = track(t)-target
    slant = np.linalg.norm(d,axis=1)
    los = np.einsum('ijk,ik->ij',basis,d/slant[:,None])
    t[abs(correction)>1e-6] = np.nan
    return t,slant/1000,los


@dataclass
class GeographicGrid:
    lon: np.ndarray
    lat: np.ndarray  # north to south
    indices: np.ndarray | None

    def sample(self, data):
        if self.indices is None:
            if data.shape != (len(self.lat),len(self.lon)):
                raise ValueError('Geographic layer does not match the output grid.')
            return data
        valid = self.indices >= 0
        out = np.full(valid.shape,np.nan,dtype=np.float32)
        out[valid] = data.ravel()[self.indices[valid]]
        return out

    def save(self, path, layers, metadata):
        from osgeo import gdal, osr
        path = Path(path)
        dx,dy = self.lon[1]-self.lon[0],self.lat[1]-self.lat[0]
        with TemporaryDirectory(dir=path.parent) as folder:
            tmp = Path(folder)/'map.tif'
            dtype = gdal.GDT_CFloat32 if any(np.iscomplexobj(v) for v in layers.values()) else gdal.GDT_Float32
            ds = gdal.GetDriverByName('GTiff').Create(str(tmp),len(self.lon),len(self.lat),
                len(layers),dtype,options=['TILED=YES','COMPRESS=DEFLATE','BIGTIFF=IF_SAFER'])
            srs = osr.SpatialReference()
            srs.ImportFromEPSG(4326)
            ds.SetProjection(srs.ExportToWkt())
            ds.SetGeoTransform((self.lon[0]-dx/2,dx,0,self.lat[0]-dy/2,0,dy))
            ds.SetMetadata({k:str(v) for k,v in metadata.items()})
            for i,(name,values) in enumerate(layers.items(),1):
                band = ds.GetRasterBand(i)
                band.SetDescription(name)
                band.SetNoDataValue(float('nan'))
                if band.WriteArray(self.sample(values)) != 0:
                    raise OSError('Could not write geocoded raster.')
                band = None
            ds.FlushCache()
            ds = None
            tmp.replace(path)


def geographic_axes(lon,lat,spacing,terrain,*,streaming=False):
    if not np.isfinite(lon).all() or not np.isfinite(lat).all():
        raise ValueError('Incomplete orbit or DEM coverage at image boundary.')
    if np.ptp(lon)>180 or np.max(abs(lat))>89:
        raise ValueError('Polar and antimeridian-crossing grids are unsupported.')
    dy = spacing/111132
    dx = dy/np.cos(np.radians(lat.mean()))
    # Include a margin for terrain variation between perimeter samples.
    pad = .04 if terrain else dy
    cols = np.arange(lon.min()-pad,lon.max()+pad+dx,dx)
    rows = np.arange(lat.max()+pad,lat.min()-pad-dy,-dy)
    if not streaming and len(cols)*len(rows)>30_000_000:
        raise ValueError('Select a coarser map spacing to stay below 30 million cells.')
    return cols,rows


def radar_blocks(track,epoch,cols,rows,dem,progress):
    """Yield geographic row strips with their valid zero-Doppler coordinates."""
    step = max(1,80000//len(cols))
    for start in range(0,len(rows),step):
        progress(start/len(rows))
        block = slice(start,start+step)
        xx,yy = np.meshgrid(cols,rows[block])
        xx,yy = xx.ravel(),yy.ravel()
        heights = dem(enu_basis(xx,yy)[:,2]) if dem else np.zeros(len(xx))
        valid = np.isfinite(heights)
        if not valid.any():
            continue
        u,d,_ = radar_coordinates(track,epoch,xx[valid],yy[valid],heights[valid])
        yield block,np.flatnonzero(valid),u,d


def geocode(track,t,r,dem=None,spacing=90.,progress=lambda fraction:None):
    """Map geographic pixel centers to nearest native cells without averaging phase."""
    if spacing<=0 or min(len(t),len(r))<2:
        raise ValueError('Expected a positive pixel spacing and at least two cells per axis.')
    y,x = np.meshgrid(np.linspace(t[0],t[-1],33),np.linspace(r[0],r[-1],33))
    normal = project(track,None,y.ravel(),1000*x.ravel(),terrain=dem,ground=True)
    lon,lat = lonlat(normal)
    cols,rows = geographic_axes(lon,lat,spacing,dem is not None)
    index = np.full((len(rows),len(cols)),-1,np.int64)
    dt,dr = np.median(np.diff(t)),np.median(np.diff(r))
    for block,valid,u,d in radar_blocks(track,t.mean(),cols,rows,dem,progress):
        a,b = np.rint((u-t[0])/dt),np.rint((d-r[0])/dr)
        ok = (a>=0)&(b>=0)&(a<len(t))&(b<len(r))
        index[block].ravel()[valid[ok]] = (a[ok]*len(r)+b[ok]).astype(np.int64)
    if not (index>=0).any():
        raise ValueError('No DEM or orbit coverage within the radar grid.')
    return GeographicGrid(cols,rows,index)


def map_layers(results,solution,frequency,reference):
    t,r,z = mosaic(results)
    layers = {'Coherence':abs(z),'Wrapped phase (rad)':np.angle(z)}
    if solution is not None:
        _,_,phase,labels = solution
        layers['Unwrapped phase (rad)'] = np.where(labels,phase,np.nan)
        layers['Component ID'] = labels
        layers['LOS toward satellite (m)'] = displacement(phase,labels,frequency,reference)
    return t,r,layers
