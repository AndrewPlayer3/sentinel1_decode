"""SNAPHU deformation unwrapping on one common repeat-pass radar grid."""
from pathlib import Path
import os
import signal
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


def mosaic(results):
    """Keep the closest native cell, choosing the burst interior at seams."""
    bursts = sorted(results, key=lambda b: b[0][0])
    axes = []
    for i in (0, 1):
        steps = np.array([np.median(np.diff(b[i])) for b in bursts])
        step = np.median(steps)
        if step <= 0 or not np.allclose(steps, step, rtol=.01):
            raise ValueError('Unwrapping requires compatible burst sampling.')
        lo = min(b[i][0] for b in bursts)
        hi = max(b[i][-1] for b in bursts)
        size = 1+round((hi-lo)/step)
        if size > 2*sum(len(b[i]) for b in bursts):
            raise ValueError('Excessive gap between bursts.')
        axes.append(lo+np.arange(size)*step)
    t,r = axes
    z = np.full((len(t),len(r)), np.nan, np.complex64)
    quality = np.full(z.shape,-1.,np.float32)
    for time,km,data in bursts:
        y = (t-time[0])/np.median(np.diff(time))
        x = (r-km[0])/np.median(np.diff(km))
        iy,ix = np.rint(y).astype(int),np.rint(x).astype(int)
        rows = np.flatnonzero((iy>=0)&(iy<len(time)))
        cols = np.flatnonzero((ix>=0)&(ix<len(km)))
        view = np.ix_(rows,cols)
        values = data[np.ix_(iy[rows],ix[cols])]
        score = np.minimum(iy[rows],len(time)-1-iy[rows])[:,None]
        use = np.isfinite(values) & (score>quality[view])
        z[view] = np.where(use,values,z[view])
        quality[view] = np.where(use,score,quality[view])
    return t,r,z


def tile_grid(shape, workers=None):
    """Favor square tiles with at least 384 native cells on each split axis."""
    cpus = os.cpu_count() or 1
    limit = min(cpus,8 if workers is None else workers)
    rows,cols = shape
    if min(shape)<384 or rows*cols<512*512:
        return 1,1
    ny = nx = 1
    while 2*ny*nx <= limit:
        if rows/ny > cols/nx:
            if rows//(2*ny)<384:
                break
            ny *= 2
        elif cols//(2*nx)>=384:
            nx *= 2
        else:
            break
    return ny,nx


def _run(cmd,path,progress):
    with (path/'log').open('w') as log:
        with subprocess.Popen(cmd,cwd=path,stdout=log,stderr=log,
                              start_new_session=os.name=='posix') as proc:
            try:
                while proc.poll() is None:
                    progress()
                    try:
                        proc.wait(timeout=.2)
                    except subprocess.TimeoutExpired:
                        pass
            finally:
                if proc.poll() is None:
                    if os.name=='posix':
                        try:
                            os.killpg(proc.pid,signal.SIGKILL)
                        except ProcessLookupError:
                            pass
                    else:
                        proc.kill()
    if proc.returncode:
        raise RuntimeError((path/'log').read_text(errors='replace')[-1200:])


def unwrap(z, looks, threshold, progress=lambda: None, workers=None, status=lambda text: None):
    """Return unwrapped radians and SNAPHU reliable component IDs."""
    exe = shutil.which('snaphu')
    if not exe:
        raise RuntimeError('Install the SNAPHU executable and add it to PATH.')
    if np.prod(looks) <= 1:
        raise ValueError('Use more than one look for coherence-based unwrapping.')
    valid = np.isfinite(z) & (abs(z)>=threshold) & (abs(z)>0)
    if not valid.any():
        raise ValueError('No pixels pass the coherence mask.')
    with TemporaryDirectory() as folder:
        path = Path(folder)
        np.where(valid,z,0).astype('c8').tofile(path/'igram')
        np.where(valid,abs(z).clip(0,1),0).astype('f4').tofile(path/'corr')
        valid.astype('u1').tofile(path/'mask')
        config = ['INFILEFORMAT COMPLEX_DATA','CORRFILEFORMAT FLOAT_DATA',
                  'OUTFILEFORMAT FLOAT_DATA',
                  'MINCONNCOMPFRAC 0.001',f'NCORRLOOKS {int(np.prod(looks))}']
        (path/'config').write_text('\n'.join(config)+'\n')
        base = [exe,'-d','-f','config','-c','corr','-M','mask']
        image = ['-o','phase','igram',str(z.shape[1])]
        ny,nx = tile_grid(z.shape,workers)
        parallel = ny*nx>1
        if parallel:
            status(f'SNAPHU • {ny} × {nx} tiles • {ny*nx} workers')
            tiles = ['--tile',str(ny),str(nx),'128' if ny>1 else '0',
                     '128' if nx>1 else '0','--nproc',str(ny*nx)]
            try:
                _run(base+tiles+image,path,progress)
                # Per-tile component IDs split coherent regions at tile edges.
                # Recompute reliability once on the entire assembled phase.
                status('SNAPHU • rebuilding connected components…')
                config[0] = 'INFILEFORMAT FLOAT_DATA'
                config.append('UNWRAPPEDINFILEFORMAT FLOAT_DATA')
                (path/'config').write_text('\n'.join(config)+'\n')
                _run(base+['-G','labels','phase',str(z.shape[1])],path,progress)
            except RuntimeError:
                status('SNAPHU • tile processing failed, retrying serially…')
                parallel = False
        if not parallel:
            config[0] = 'INFILEFORMAT COMPLEX_DATA'
            (path/'config').write_text('\n'.join(config)+'\n')
            _run(base+['-g','labels']+image,path,progress)
        phase = np.fromfile(path/'phase','f4').reshape(z.shape)
        labels = np.fromfile(path/'labels','u1').reshape(z.shape)
    labels[~valid] = 0
    phase[~valid] = np.nan
    if not labels.any():
        raise ValueError('SNAPHU found no reliable connected component.')
    return phase,labels


def displacement(phase, labels, frequency, reference=None):
    """Toward satellite is positive for A times conjugate B."""
    if reference is None:
        component = np.argmax(np.bincount(labels.ravel())[1:])+1
        offset = np.median(phase[labels==component])
    else:
        component = labels[reference]
        if not component:
            raise ValueError('Choose a point inside a reliable component.')
        offset = phase[reference]
    scale = -299792458/(4*np.pi*frequency)
    return np.where(labels==component,(phase-offset)*scale,np.nan)
