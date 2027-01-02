"""InSAR controls and linked radar-grid displays for registered repeat passes."""
from pathlib import Path
import numpy as np
from PySide6.QtCore import Qt, QRectF
from PySide6.QtWidgets import (QWidget, QHBoxLayout, QVBoxLayout, QPushButton,
    QComboBox, QLabel, QFileDialog, QMessageBox, QProgressDialog, QSpinBox, QDoubleSpinBox)

import pyqtgraph as pg
from viewer_unwrap import mosaic, unwrap, displacement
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
        self.orbit.addItems(['Smoothed onboard','Precise POEORB pair…','Restituted RESORB pair…'])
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
        pooling = QHBoxLayout()
        layout.addLayout(pooling)
        self.az_looks = QSpinBox()
        self.rg_looks = QSpinBox()
        for box,label,default,field in ((self.az_looks,'Azimuth looks',5,'rows'),
                                        (self.rg_looks,'Range looks',25,'cols')):
            box.setRange(1, min(256,min(getattr(s,field)//2 for s,_ in comparison.panes[0].tiles)))
            box.setValue(default)
            pooling.addWidget(QLabel(label))
            pooling.addWidget(box)
        pooling.addWidget(QLabel('Apply with Generate maps • 1 × 1 gives unit coherence for nonzero samples'))
        pooling.addStretch()
        self.spacing = QSpinBox()
        self.spacing.setRange(10,2000)
        self.spacing.setValue(90)
        self.spacing.setSuffix(" m")
        self.geocode = QPushButton("Geocode…")
        self.geocode.setEnabled(False)
        self.geocode.clicked.connect(self.open_map)
        pooling.addWidget(QLabel("Map spacing"))
        pooling.addWidget(self.spacing)
        pooling.addWidget(self.geocode)
        actions = QHBoxLayout()
        layout.addLayout(actions)
        self.solve = QPushButton('Unwrap with SNAPHU')
        self.solve.setEnabled(False)
        self.solve.clicked.connect(self.run_snaphu)
        self.layer = QComboBox()
        self.layer.addItems(['Wrapped phase','Unwrapped phase','LOS displacement','Components'])
        self.layer.setEnabled(False)
        self.layer.currentIndexChanged.connect(self.redraw)
        self.reset_ref = QPushButton('Use component median')
        self.reset_ref.setEnabled(False)
        self.reset_ref.clicked.connect(self.reset_reference)
        self.readout = QLabel()
        for widget in (self.solve,self.layer,self.reset_ref,self.readout):
            actions.addWidget(widget)
        actions.addStretch()
        self.solution = None
        self.reference = None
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
        self.plots[0].scene().sigMouseClicked.connect(self.pick_reference)
        self.luts = [pg.colormap.get(name).getLookupTable(nPts=256)
                     for name in ('CET-C2','viridis')]

    def generate(self):
        c = self.comparison
        segments = [s for s,_ in c.panes[0].tiles]
        looks = self.az_looks.value(), self.rg_looks.value()
        kind = (None,'POEORB','RESORB')[self.orbit.currentIndex()]
        files = []
        if self.orbit.currentIndex():
            for label,path in zip('AB',c.paths):
                name = QFileDialog.getOpenFileName(self,f'{kind} for {label} • {path.name}',
                                                   '', 'Orbit (*.EOF *.eof *.zip *.ZIP)')[0]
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
            tracks = orbits(c.paths,segments,files,kind)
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
                results.append(interferogram(a,b,s,tracks,dem,update,looks))
                done += s.rows
            self.solution = None
            self.reference = None
            self.results = results
            self.frequency = tracks[2]
            self.primary = tracks[0]
            self.dem_path = name
            self.geocode.setEnabled(True)
            self.solve.setEnabled(True)
            self.layer.setCurrentIndex(0)
            self.layer.setEnabled(False)
            self.reset_ref.setEnabled(False)
            self.readout.clear()
            self.looks = looks
            self.model = kind or "smooth"
            self.sources = [str(p) for p in c.paths]+files+[name]
            self.status.setText(f'{self.orbit.currentText()} • {Path(name).name if name else "WGS84"}'
                                f' • {len(results)} bursts • {looks[0]} × {looks[1]} • A × conjugate B')
            self.redraw()
            self.plots[0].autoRange()
            self.save.setEnabled(True)
        except InterruptedError:
            return
        except Exception as exc:
            QMessageBox.warning(self,'Could not generate maps',str(exc))
        finally:
            bar.close()

    def open_map(self):
        from viewer_geocode import geocode, map_layers
        from viewer_map_panel import GeographicPanel
        bar = QProgressDialog('Geocoding radar grid…','Cancel',0,1000,self)
        bar.setWindowModality(Qt.WindowModal)
        bar.setMinimumDuration(0)
        def advance(fraction):
            bar.setValue(round(fraction*1000))
            if bar.wasCanceled():
                raise InterruptedError
        try:
            advance(0)
            t,r,layers = map_layers(self.results,self.solution,self.frequency,self.reference)
            dem = open_dem(self.dem_path,strict=False) if self.dem_path else None
            spacing = self.spacing.value()
            grid = geocode(self.primary,t,r,dem,spacing,advance)
            metadata = dict(spacing_m=spacing,orbit=self.model,looks=self.looks,
                            sources=self.sources,reference_rc=self.reference or 'largest component median',
                            radar_frequency_hz=self.frequency)
            if self.solution is not None:
                metadata['unwrap_threshold'] = self.solve_threshold
            GeographicPanel(self,grid,layers,metadata).show()
        except InterruptedError:
            pass
        except Exception as exc:
            QMessageBox.warning(self,'Geocoding failed',str(exc))
        finally:
            bar.close()

    def run_snaphu(self):
        bar = QProgressDialog('SNAPHU • unwrapping the swath…','Cancel',0,0,self)
        bar.setWindowModality(Qt.WindowModal)
        bar.show()
        from PySide6.QtWidgets import QApplication
        def check():
            QApplication.processEvents()
            if bar.wasCanceled():
                raise InterruptedError
        try:
            check()
            t,r,z = mosaic(self.results)
            threshold = self.threshold.value()
            phase,labels = unwrap(z,self.looks,threshold,check)
            self.solution = t,r,phase,labels
            self.solve_threshold = threshold
            self.reference = None
            self.layer.setEnabled(True)
            self.reset_ref.setEnabled(True)
            self.layer.setCurrentIndex(2)
            self.redraw()
        except InterruptedError:
            pass
        except Exception as exc:
            QMessageBox.warning(self,'Unwrapping failed',str(exc))
        finally:
            bar.close()

    def reset_reference(self):
        self.reference = None
        self.redraw()

    def pick_reference(self,event):
        if self.solution is None or self.layer.currentIndex()!=2 or event.button()!=Qt.LeftButton:
            return
        t,r,phase,labels = self.solution
        point = self.plots[0].getViewBox().mapSceneToView(event.scenePos())
        row = round((point.y()-t[0])/(t[1]-t[0]))
        col = round((point.x()-r[0])/(r[1]-r[0]))
        if 0<=row<len(t) and 0<=col<len(r) and labels[row,col]:
            self.reference = row,col
            self.redraw()

    def show_solution(self):
        t,r,phase,labels = self.solution
        mode = self.layer.currentIndex()
        if mode==2:
            values = displacement(phase,labels,self.frequency,self.reference)
            title = 'Relative LOS (m) • positive toward satellite'
            limit = max(.001,float(np.nanpercentile(abs(values),99.5)))
            levels = (-limit,limit)
            lut = pg.colormap.get('CET-D1').getLookupTable(nPts=256)
        elif mode==1:
            values = np.where(labels,phase,np.nan)
            title = 'Unwrapped phase (rad) • separate offsets per component'
            low,high = np.nanpercentile(values,[.5,99.5])
            levels = (low,max(high,low+.001))
            lut = self.luts[1]
        else:
            values = labels
            title = 'SNAPHU component IDs • 0 excluded'
            levels = (0,int(labels.max()))
            lut = self.luts[1]
        dt,dr = t[1]-t[0],r[1]-r[0]
        item = pg.ImageItem(values,axisOrder='row-major',lut=lut,levels=levels)
        item.setRect(QRectF(r[0]-dr/2,t[0]-dt/2,dr*len(r),dt*len(t)))
        plot = self.plots[0]
        plot.addItem(item)
        plot.setTitle(f'{title}  [{levels[0]:.3g}, {levels[1]:.3g}]')
        note = f'Mask {self.solve_threshold:.2f} • rerun to change'
        if mode==2:
            note += ' • click to set zero'
            if self.reference is None:
                note += ' • largest component median'
            else:
                y,x = self.reference
                plot.plot([r[x]],[t[y]],symbol='+',symbolPen='k',symbolSize=14)
                note += f' • {r[x]:.3f} km, {t[y]:.3f} s'
        self.readout.setText(note)

    def redraw(self):
        for p in self.plots:
            p.clear()
        derived = self.solution is not None and self.layer.currentIndex()!=0
        if derived:
            self.show_solution()
        else:
            self.readout.clear()
            self.plots[0].setTitle('Wrapped phase (−π to π rad)')
        for t,r,z in self.results:
            dt,dr = t[1]-t[0],r[1]-r[0]
            rect = QRectF(r[0]-dr/2,t[0]-dt/2,dr*len(r),dt*len(t))
            coherence = abs(z)
            phase = np.where(coherence>=self.threshold.value(),np.angle(z),np.nan)
            for i,data in enumerate((phase,coherence)):
                if derived and i==0:
                    continue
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
            if self.solution is not None:
                t,r,phase,labels = self.solution
                arrays.update(mosaic_time_s=t,mosaic_slant_km=r,unwrapped_rad=phase,
                              component_id=labels,unwrap_threshold=self.solve_threshold,
                              reference_rc=self.reference or (-1,-1),radar_frequency_hz=self.frequency,
                              los_toward_m=displacement(phase,labels,self.frequency,self.reference))
            try:
                np.savez(path,sources=self.sources,orbit_model=self.model,
                         azimuth_looks=self.looks[0],range_looks=self.looks[1],**arrays)
            except OSError as exc:
                QMessageBox.warning(self,'Save failed',str(exc))
