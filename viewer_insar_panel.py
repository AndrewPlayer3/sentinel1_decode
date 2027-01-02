"""InSAR controls and linked radar-grid displays for registered repeat passes."""
from pathlib import Path
import numpy as np
from PySide6.QtCore import Qt, QRectF
from PySide6.QtWidgets import (QWidget, QHBoxLayout, QVBoxLayout, QPushButton,
    QComboBox, QLabel, QFileDialog, QMessageBox, QProgressDialog, QDoubleSpinBox)

import pyqtgraph as pg
from viewer_insar import download_dem, open_dem, orbits, interferogram


class InSARPanel(QWidget):
    def __init__(self, comparison):
        super().__init__(comparison, Qt.Window)
        self.setAttribute(Qt.WA_DeleteOnClose)
        self.setWindowTitle('Interferometry • '+comparison.paths[0].name)
        self.resize(1250,750)
        self.comparison = comparison
        layout = QVBoxLayout(self)
        controls = QHBoxLayout()
        layout.addLayout(controls)
        self.orbit = QComboBox()
        self.orbit.addItems(['Smoothed onboard','Precise POEORB pair…'])
        self.terrain = QComboBox()
        self.terrain.addItems(['WGS84 ellipsoid','Local DEM…','Download DEM…'])
        self.terrain.setToolTip('EPSG:4326 GeoTIFF with heights above the WGS84 ellipsoid in meters')
        run = QPushButton('Generate maps')
        run.clicked.connect(self.generate)
        self.threshold = QDoubleSpinBox()
        self.threshold.setRange(0,1)
        self.threshold.setSingleStep(.05)
        self.threshold.setValue(.3)
        self.threshold.valueChanged.connect(self.redraw)
        self.save = QPushButton('Save NPZ…')
        self.save.clicked.connect(self.export)
        self.save.setEnabled(False)
        for widget in (self.orbit,self.terrain,run,QLabel('Mask phase below'),self.threshold,self.save):
            controls.addWidget(widget)
        self.status = QLabel('A × conjugate B • 5 azimuth × 25 range samples per cell')
        layout.addWidget(self.status)
        maps = QHBoxLayout()
        layout.addLayout(maps,1)
        self.plots = []
        self.results = []
        for title in ('Wrapped phase (−π to π rad)','Coherence (0 to 1)'):
            p = pg.PlotWidget(title=title)
            p.setLabel('bottom','Slant range',units='km')
            p.setLabel('left','Azimuth time',units='s')
            maps.addWidget(p)
            self.plots.append(p)
        self.plots[1].setXLink(self.plots[0])
        self.plots[1].setYLink(self.plots[0])
        self.luts = [pg.colormap.get(name).getLookupTable(nPts=256)
                     for name in ('CET-C2','viridis')]

    def generate(self):
        c = self.comparison
        segments = [s for s,_ in c.panes[0].tiles]
        files = []
        if self.orbit.currentIndex():
            for label,path in zip('AB',c.paths):
                name = QFileDialog.getOpenFileName(self,f'POEORB for {label} • {path.name}',
                                                   '', 'Orbit (*.EOF *.eof *.zip)')[0]
                if not name:
                    return
                files.append(name)
        terrain = self.terrain.currentIndex()
        name = ''
        if terrain:
            dialog = QFileDialog.getOpenFileName if terrain==1 else QFileDialog.getSaveFileName
            name = dialog(self,'WGS84 ellipsoidal heights • EPSG:4326','','GeoTIFF (*.tif *.tiff)')[0]
            if not name:
                return
        bar = QProgressDialog('Preparing geometry…','Cancel',0,sum(s.rows for s in segments),self)
        bar.setWindowModality(Qt.WindowModal)
        bar.setMinimumDuration(0)
        results = []
        done = 0
        def update(row):
            bar.setValue(done+row)
            if bar.wasCanceled():
                raise InterruptedError
        try:
            update(0)
            tracks = orbits(c.paths,segments,files)
            if terrain==2:
                bar.setLabelText('Downloading Copernicus DEM and converting heights…')
                update(0)
                download_dem(Path(name),tracks[0],segments)
            dem = open_dem(name) if terrain else None
            for s in segments:
                bar.setLabelText(f'Processing {s.swath} burst {s.index}')
                update(0)
                sl = np.s_[s.row:s.row+s.rows,s.col:s.col+s.cols]
                a,b = [p.swath_data[s.swath][sl] for p in c.panes]
                results.append(interferogram(a,b,s,tracks,dem,update))
                done += s.rows
            self.results = results
            self.sources = [str(p) for p in c.paths]+files+[name]
            self.status.setText(f'{self.orbit.currentText()} • {Path(name).name if name else "WGS84"}'
                                f' • {len(results)} bursts • 5 × 25 • A × conjugate B')
            self.redraw()
            self.plots[0].autoRange()
            self.save.setEnabled(True)
        except InterruptedError:
            return
        except Exception as exc:
            QMessageBox.warning(self,'Could not generate maps',str(exc))
        finally:
            bar.close()

    def redraw(self):
        for p in self.plots:
            p.clear()
        for t,r,z in self.results:
            dt,dr = t[1]-t[0],r[1]-r[0]
            rect = QRectF(r[0]-dr/2,t[0]-dt/2,dr*len(r),dt*len(t))
            coherence = abs(z)
            phase = np.where(coherence>=self.threshold.value(),np.angle(z),np.nan)
            for i,data in enumerate((phase,coherence)):
                item = pg.ImageItem(data,axisOrder='row-major',lut=self.luts[i],
                                    levels=(0,1) if i else (-np.pi,np.pi))
                item.setRect(rect)
                self.plots[i].addItem(item)

    def export(self):
        path = QFileDialog.getSaveFileName(self,'Save normalized complex interferograms',
                                           'interferograms.npz','NumPy archive (*.npz)')[0]
        if path:
            arrays = {f'{key}_{s.index}':value
                      for (s,_),result in zip(self.comparison.panes[0].tiles,self.results)
                      for key,value in zip(('time_s','slant_km','complex_coherence'),result)}
            try:
                np.savez(path,sources=self.sources,**arrays)
            except OSError as exc:
                QMessageBox.warning(self,'Save failed',str(exc))
