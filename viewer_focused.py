"""Terrain geocoding for focused CF32 swaths, without an interferometric pair."""
import numpy as np

from viewer_downloads import focused_orbit
from viewer_geocode import GeographicGrid, geographic_axes, radar_blocks
from viewer_insar import cached_dem_path, download_dem, grid, lonlat, open_dem
from viewer_tops import project


def multilook(segment,data,spacing):
    """Average native power in approximately map-sized blocks before decimation."""
    # Approximate horizontal range spacing using a nominal 35 degree incidence.
    # Only affects the display filter, never the terrain projection.
    az = segment.azimuth_spacing_m or 7000*segment.azimuth.step
    rg = 1000*segment.slant.step/np.sin(np.radians(35))
    ny = min(segment.rows,max(1,round(spacing/az)))
    nx = min(segment.cols,max(1,round(spacing/rg)))
    if ny==nx==1:
        return None
    starts = np.arange(0,segment.cols,nx)
    widths = np.minimum(nx,segment.cols-starts)
    result = np.empty(((segment.rows+ny-1)//ny,len(starts)),np.float32)
    # Squaring high-amplitude focused samples can overflow float32.
    stride = ny*max(1,128//ny)
    for i in range(0,segment.rows,stride):
        rows = min(stride,segment.rows-i)
        block = data[segment.row+i:segment.row+i+rows,segment.col:segment.col+segment.cols]
        power = np.square(np.abs(block),dtype=np.float64)
        heights = np.minimum(ny,rows-np.arange(0,rows,ny))
        sums = np.add.reduceat(np.add.reduceat(power,starts,axis=1),np.arange(0,rows,ny),axis=0)
        result[i//ny:i//ny+len(heights)] = 10*np.log10(sums/(heights[:,None]*widths)+1e-24)
    return result,ny,nx


def sample_bursts(segments,arrays,time,slant,looks):
    """Nearest complex sample. Prefer the most interior burst in overlaps."""
    values = np.full(time.shape,complex(np.nan,np.nan),dtype=np.complex64)
    intensity = np.full(time.shape,np.nan,np.float32)
    swath = np.full(time.shape,-1,dtype=int)
    names = {name:i for i,name in enumerate(arrays)}
    az_quality = np.full(time.shape,-1.)
    range_quality = np.full(time.shape,-1.)
    lo,hi = np.nanmin(time),np.nanmax(time)
    for s,look in zip(segments,looks):
        if hi < s.azimuth.start-.5*s.azimuth.step or lo > s.azimuth.start+(s.rows-.5)*s.azimuth.step:
            continue
        y = np.rint((time-s.azimuth.start)/s.azimuth.step)
        x = np.rint((slant-s.slant.start)/s.slant.step)
        inside = (y>=0)&(y<s.rows)&(x>=0)&(x<s.cols)
        if not inside.any():
            continue
        # Keep cross-swath seams stable across burst boundaries. Inside a
        # swath, choose by azimuth margin alone to avoid burst-edge artifacts.
        az = np.minimum(y+.5,s.rows-.5-y)/s.rows
        rg = np.minimum(x+.5,s.cols-.5-x)/s.cols
        better = np.where(swath==names[s.swath],az>az_quality,rg>range_quality)
        idx = np.flatnonzero(inside & better)
        iy,ix = y[idx].astype(int),x[idx].astype(int)
        samples = arrays[s.swath][s.row+iy,s.col+ix]
        good = np.isfinite(samples)
        values[idx[good]] = samples[good]
        swath[idx[good]] = names[s.swath]
        az_quality[idx[good]] = az[idx[good]]
        range_quality[idx[good]] = rg[idx[good]]
        if look is not None:
            db,ny,nx = look
            intensity[idx[good]] = db[iy[good]//ny,ix[good]//nx]
        else:
            intensity[idx[good]] = 20*np.log10(abs(samples[good])+1e-12)
    return values,intensity


def geocode_focused(track,segments,arrays,dem,spacing,progress=lambda f:None):
    if spacing<=0 or not segments:
        raise ValueError('Select a focused image and a positive map spacing.')
    # Map each actual burst footprint. Interleaved swaths need not share a PRF,
    # sampling rate or starting slant range.
    time,slant = np.concatenate([grid(s,9,17) for s in segments],axis=1)
    normal = project(track,None,time,slant,terrain=dem,ground=True)
    cols,rows = geographic_axes(*lonlat(normal),spacing,True)
    image = np.full((len(rows),len(cols)),complex(np.nan,np.nan),np.complex64)
    intensity = np.full(image.shape,np.nan,np.float32)
    looks = []
    for i,s in enumerate(segments):
        progress(.2*i/len(segments))
        looks.append(multilook(s,arrays[s.swath],spacing))
    for block,valid,t,r in radar_blocks(track,time.mean(),cols,rows,dem,lambda f:progress(.2+.8*f)):
        z,db = sample_bursts(segments,arrays,t,r,looks)
        image[block].ravel()[valid] = z
        intensity[block].ravel()[valid] = db
    if not np.isfinite(image).any():
        raise ValueError('No valid focused samples in the geocoded footprint.')
    return GeographicGrid(cols,rows,None),image,intensity


def focused_map(paths,origin,segments,arrays,spacing,cache,report):
    path = paths[segments[0].swath]
    track,kind,source = focused_orbit(path,origin,cache,report)
    dem_path = cached_dem_path(cache,path,segments,kind if kind!='Smoothed Level-0' else None)
    if not dem_path.exists():
        report(f'{kind} • downloading Copernicus DEM and converting heights…')
        download_dem(dem_path,track,segments)
    report(f'{kind} • opening terrain…')
    dem = open_dem(dem_path,strict=False)
    def progress(fraction):
        report(f'{kind} • geocoding focused image • {fraction:.0%}')
    geo,image,intensity = geocode_focused(track,segments,arrays,dem,spacing,progress)
    names = dict.fromkeys(s.swath for s in segments)
    metadata = dict(orbit=kind,orbit_details=source,dem=str(dem_path),spacing_m=spacing,
                    sources=[str(paths[name]) for name in names],
                    segments=[(s.swath,s.index) for s in segments],resampling='nearest')
    return geo,image,intensity,metadata
