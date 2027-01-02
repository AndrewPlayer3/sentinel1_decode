"""InSAR controls and linked radar-grid displays for registered repeat passes."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from queue import SimpleQueue
from threading import Event
import numpy as np
from PySide6.QtCore import Qt, QRectF, QStandardPaths, QEventLoop, QTimer
from PySide6.QtWidgets import (QWidget, QHBoxLayout, QVBoxLayout, QPushButton,
    QCheckBox, QComboBox, QLabel, QFileDialog, QMessageBox, QProgressDialog, QSpinBox, QDoubleSpinBox)

import pyqtgraph as pg
from viewer_downloads import bounds, orbit_pair, weather_pair
from viewer_era5 import correction, corrected_los
from viewer_unwrap import mosaic, unwrap, displacement
from viewer_insar import cached_dem_path, download_dem, open_dem, orbits, interferogram


def background(bar, task):
    """Run network and preparation work without blocking Qt or touching widgets off-thread."""
    messages = SimpleQueue()
    cancelled = Event()
    loop = QEventLoop()
    timer = QTimer()
    def report(message):
        if cancelled.is_set():
            raise InterruptedError
        if message:
            messages.put(message)
    with ThreadPoolExecutor(max_workers=1) as pool:
        future = pool.submit(task,report)
        def poll():
            if bar.wasCanceled():
                cancelled.set()
            while not messages.empty():
                bar.setLabelText(messages.get())
            if future.done():
                loop.quit()
        timer.timeout.connect(poll)
        timer.start(100)
        loop.exec()
        timer.stop()
        report(None)
        return future.result()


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
        self.cache = Path(QStandardPaths.writableLocation(QStandardPaths.GenericCacheLocation))/'sentinel1_decode'
        self.auto_orbits = QCheckBox('Auto orbits')
        self.auto_orbits.setToolTip('Download a verified ESA POEORB pair, falling back to RESORB')
        self.auto_orbits.toggled.connect(self.orbit.setDisabled)
        self.auto_era5 = QCheckBox('ERA5 correction')
        self.auto_era5.setToolTip('Download weather (~1 GB per new pair), unwrap with SNAPHU and correct LOS')
        self.terrain = QComboBox()
        self.terrain.addItems(['WGS84 ellipsoid','Local DEM…','Download DEM…','Automatic DEM'])
        self.implicit_dem = False
        self.auto_era5.toggled.connect(self.toggle_weather)
        self.terrain.currentIndexChanged.connect(self.terrain_changed)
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
        for widget in (self.auto_orbits,self.orbit,self.terrain,self.auto_era5,run,QLabel('Mask phase below'),self.threshold,self.save):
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
        self.workers = QSpinBox()
        self.workers.setRange(0,32)
        self.workers.setSpecialValueText('Auto')
        self.workers.setToolTip('Maximum SNAPHU processes. Auto uses up to 8. Set 1 for a single tile.')
        self.solve = QPushButton('Unwrap with SNAPHU')
        self.solve.setEnabled(False)
        self.solve.clicked.connect(self.run_snaphu)
        self.layer = QComboBox()
        self.layer.addItems(['Wrapped phase','Unwrapped phase','LOS displacement','Components','ERA5 LOS'])
        self.weather = QPushButton('Load ERA5…')
        self.weather.setToolTip('After unwrapping with a DEM, load a pair from viewer_era5.py')
        self.weather.clicked.connect(self.load_era5)
        self.clear_weather()
        self.layer.setEnabled(False)
        self.layer.currentIndexChanged.connect(self.redraw)
        self.reset_ref = QPushButton('Use component median')
        self.reset_ref.setEnabled(False)
        self.reset_ref.clicked.connect(self.reset_reference)
        self.readout = QLabel()
        for widget in (self.solve,QLabel("Workers"),self.workers,self.weather,self.layer,self.reset_ref,self.readout):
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

    def toggle_weather(self, enabled):
        if enabled and self.terrain.currentIndex()==0:
            self.terrain.setCurrentIndex(3)
            self.implicit_dem = True
        elif not enabled and self.implicit_dem:
            self.terrain.setCurrentIndex(0)

    def terrain_changed(self, index):
        self.implicit_dem = False
        if index==0:
            self.auto_era5.setChecked(False)

    def generate(self):
        c = self.comparison
        segments = [s for s,_ in c.panes[0].tiles]
        looks = self.az_looks.value(), self.rg_looks.value()
        kind = (None,'POEORB','RESORB')[self.orbit.currentIndex()]
        files = []
        if not self.auto_orbits.isChecked() and self.orbit.currentIndex():
            for label,path in zip('AB',c.paths):
                name = QFileDialog.getOpenFileName(self,f'{kind} for {label} • {path.name}',
                                                   '', 'Orbit (*.EOF *.eof *.zip *.ZIP)')[0]
                if not name:
                    return
                files.append(name)
        terrain = self.terrain.currentIndex()
        name = ''
        if terrain in (1,2):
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
            if self.auto_orbits.isChecked():
                files,kind = background(bar,lambda report: orbit_pair(c.paths,self.cache,report))
            tracks = orbits(c.paths,segments,files,kind)
            if terrain==3:
                name = str(cached_dem_path(self.cache,c.paths[0],segments,kind))
            if terrain==2 or (terrain==3 and not Path(name).exists()):
                bar.setLabelText('Downloading Copernicus DEM and converting heights…')
                update(0)
                background(bar,lambda report: download_dem(Path(name),tracks[0],segments))
            dem = open_dem(name) if terrain else None
            for s in segments:
                bar.setLabelText(f'Processing {s.swath} burst {s.index}')
                update(0)
                sl = np.s_[s.row:s.row+s.rows,s.col:s.col+s.cols]
                a,b = [p.swath_data[s.swath][sl] for p in c.panes]
                results.append(interferogram(a,b,s,tracks,dem,update,looks))
                done += s.rows
            self.clear_weather()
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
            self.status.setText(f'{kind or self.orbit.currentText()} • {Path(name).name if name else "WGS84"}'
                                f' • {len(results)} bursts • {looks[0]} × {looks[1]} • A × conjugate B')
            self.redraw()
            self.plots[0].autoRange()
            self.save.setEnabled(True)
            if self.auto_era5.isChecked():
                bar.close()
                self.run_snaphu()
                if self.solution is not None:
                    self.download_weather(segments)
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
            if self.era5 is not None:
                metadata['era5_file'] = self.era5_file
                layers['ERA5 delay B − A (m)'] = self.era5.sum(axis=-1)
                layers['LOS ERA5 corrected (m)'] = corrected_los(
                    layers['LOS toward satellite (m)'],self.era5,self.reference)
            gnss = (tuple(self.comparison.paths),self.primary,float(t.mean()),self.cache)
            if self.era5 is not None:
                gnss += ((t,r,self.dem_path,self.reference),)
            GeographicPanel(self,grid,layers,metadata,gnss).show()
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
            phase,labels = unwrap(z,self.looks,threshold,check,
                                  workers=self.workers.value() or None,status=bar.setLabelText)
            self.weather.setEnabled(bool(self.dem_path))
            self.solution = t,r,phase,labels
            self.solve_threshold = threshold
            self.reference = None
            self.layer.setEnabled(True)
            self.reset_ref.setEnabled(True)
            self.layer.setCurrentIndex(2 if self.era5 is None else 4)
            self.redraw()
        except InterruptedError:
            pass
        except Exception as exc:
            QMessageBox.warning(self,'Unwrapping failed',str(exc))
        finally:
            bar.close()

    def clear_weather(self):
        self.era5 = None
        self.weather.setEnabled(False)
        self.layer.model().item(4).setEnabled(False)

    def download_weather(self,segments):
        bar = QProgressDialog('Preparing ERA5…','Cancel',0,0,self)
        bar.setWindowModality(Qt.WindowModal)
        bar.show()
        try:
            extent = bounds(self.primary,segments)
            package = background(bar,lambda report: weather_pair(
                self.comparison.paths,extent,self.cache,report))
        except InterruptedError:
            return
        except Exception as exc:
            QMessageBox.warning(self,'ERA5 download failed',str(exc))
            return
        finally:
            bar.close()
        self.apply_weather(str(package))

    def load_era5(self):
        name = QFileDialog.getOpenFileName(self,'ERA5 delay for this pair','','ERA5 (*.npz)')[0]
        if name:
            self.apply_weather(name)

    def apply_weather(self,name):
        bar = QProgressDialog('Projecting ERA5 delays…','Cancel',0,1000,self)
        bar.setWindowModality(Qt.WindowModal)
        bar.setMinimumDuration(0)
        def advance(f):
            bar.setValue(round(f*1000))
            if bar.wasCanceled():
                raise InterruptedError
        try:
            t,r = self.solution[:2]
            delay = correction(name,self.comparison.paths,self.primary,t,r,
                               open_dem(self.dem_path),advance)
            self.era5,self.era5_file = delay,name
            self.layer.model().item(4).setEnabled(True)
            self.layer.setCurrentIndex(4)
            self.redraw()
        except InterruptedError:
            pass
        except Exception as exc:
            QMessageBox.warning(self,'ERA5 correction failed',str(exc))
        finally:
            bar.close()

    def reset_reference(self):
        self.reference = None
        self.redraw()

    def pick_reference(self,event):
        if self.solution is None or self.layer.currentIndex() not in (2,4) or event.button()!=Qt.LeftButton:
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
        if mode in (2,4):
            values = displacement(phase,labels,self.frequency,self.reference)
            title = 'Relative LOS (m) • positive toward satellite'
            if mode==4:
                values = corrected_los(values,self.era5,self.reference)
                title = 'ERA5 corrected • '+title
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
        if mode in (2,4):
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
                if self.era5 is not None:
                    arrays.update(era5_file=self.era5_file,era5_dry_b_minus_a_m=self.era5[...,0],
                                  era5_wet_b_minus_a_m=self.era5[...,1],
                                  los_era5_toward_m=corrected_los(
                                      arrays['los_toward_m'],self.era5,self.reference))
            try:
                np.savez(path,sources=self.sources,orbit_model=self.model,
                         azimuth_looks=self.looks[0],range_looks=self.looks[1],**arrays)
            except OSError as exc:
                QMessageBox.warning(self,'Save failed',str(exc))
