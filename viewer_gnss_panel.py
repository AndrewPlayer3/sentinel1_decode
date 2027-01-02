"""Station overlays and independent LOS validation in the geocoded viewer."""
import csv

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (QWidget,QVBoxLayout,QHBoxLayout,QLabel,QComboBox,
    QTableWidget,QTableWidgetItem,QAbstractItemView,QPushButton,QFileDialog,
    QSpinBox,QDoubleSpinBox,QProgressDialog,QMessageBox,QHeaderView)

from viewer_gnss import gather,compare,cells
from viewer_trop import combined,coordinates
from viewer_era5 import corrected_los
from viewer_insar_panel import background


HYBRID = 'LOS ERA5 + GNSS (m)'
ADJUSTMENT = 'GNSS slant adjustment (m)'


class StationPanel(QWidget):
    def __init__(self,viewer,paths,track,epoch,cache,geometry=None):
        super().__init__(viewer)
        self.viewer = viewer
        self.geometry = geometry
        self.samples = {}
        self.paths,self.track,self.epoch,self.cache = paths,track,epoch,cache
        self.rows = []
        self.keys = ['radar_m']
        if 'LOS ERA5 corrected (m)' in viewer.layers:
            self.keys.append('era5_m')
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0,0,0,0)
        controls = QHBoxLayout()
        layout.addLayout(controls)
        self.radius = QSpinBox()
        self.radius.setRange(10,5000)
        self.radius.setValue(300)
        self.radius.setSuffix(' m')
        self.threshold = QDoubleSpinBox()
        self.threshold.setRange(0,1)
        self.threshold.setSingleStep(.05)
        self.threshold.setValue(.4)
        run = QPushButton('Fetch visible stations')
        run.clicked.connect(self.load)
        self.save = QPushButton('Save CSV…')
        self.save.setEnabled(False)
        self.save.clicked.connect(self.export)
        for item in (QLabel('Radius'),self.radius,QLabel('Min coherence'),self.threshold,run,self.save):
            controls.addWidget(item)
        self.combine = QPushButton('Apply ERA5 + GNSS')
        self.combine.setToolTip('Assign at least three stations to Fit. Only Test stations contribute to RMSE.')
        self.combine.setEnabled(False)
        self.combine.clicked.connect(self.apply_combined)
        if geometry is not None:
            controls.addWidget(self.combine)
        else:
            self.combine.hide()
        controls.addStretch()
        credit = QLabel('<a href="https://geodesy.unr.edu/">NGL • IGS20</a>')
        credit.setOpenExternalLinks(True)
        controls.addWidget(credit)
        self.info = QLabel('Zoom to limit the search. Requires at least five distinct radar cells per site.')
        layout.addWidget(self.info)
        self.summary = QLabel()
        layout.addWidget(self.summary)
        self.legend = QLabel()
        layout.addWidget(self.legend)
        self.table = QTableWidget()
        self.table.setMaximumHeight(220)
        self.table.hide()
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.verticalHeader().hide()
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        layout.addWidget(self.table)
        self.markers = pg.ScatterPlotItem(size=12,hoverable=True,
            tip=lambda x,y,data:self.tips[data])
        self.markers.sigClicked.connect(self.pick)
        viewer.plot.addItem(self.markers)
        self.highlight = pg.ScatterPlotItem(size=20,pen=pg.mkPen('y',width=2),brush=None)
        viewer.plot.addItem(self.highlight)
        self.table.currentCellChanged.connect(self.select)
        viewer.layer.currentIndexChanged.connect(self.refresh)

    def showEvent(self,event):
        super().showEvent(event)
        self.markers.show()
        self.highlight.show()

    def hideEvent(self,event):
        self.markers.hide()
        self.highlight.hide()
        super().hideEvent(event)

    def pick(self,item,points,event):
        self.table.selectRow(int(points[0].data()))
        self.table.scrollToItem(self.table.currentItem())

    def select(self,i,*args):
        if i>=0:
            row = self.rows[i]
            self.highlight.setData([row['lon']],[row['lat']])

    def clear_combined(self):
        if not self.samples:
            return
        if self.viewer.layer.currentText() in (HYBRID,ADJUSTMENT):
            self.viewer.layer.setCurrentText('LOS ERA5 corrected (m)')
        self.samples = {}
        self.keys.remove('hybrid_m')
        self.table.setColumnCount(9)
        for row in self.rows:
            row.pop('hybrid_m',None)
            row.pop('nearest_fit_km',None)
        self.viewer.metadata.pop('gnss_fit_sites',None)
        for key in (HYBRID,ADJUSTMENT):
            self.viewer.layer.removeItem(self.viewer.layer.findText(key))
            del self.viewer.layers[key]
        self.combine.setText('Apply ERA5 + GNSS')

    def change_role(self):
        # Invalidate the fit before a training receiver can enter validation.
        assigned = {row['site'] for row,box in zip(self.rows,self.roles) if box.currentText()=='Fit'}
        if self.samples and assigned!=self.assigned:
            self.clear_combined()
        self.refresh()

    def apply_combined(self):
        if self.samples:
            self.clear_combined()
            self.refresh()
            return
        sites = [(r['site'],r['lon'],r['lat'],r['height_m'])
                 for r,box in zip(self.rows,self.roles) if box.currentText()=='Fit']
        t,r,dem,reference = self.geometry
        v = self.viewer
        package = v.metadata['era5_file']
        bar = QProgressDialog('Preparing GNSS delay adjustment…','Cancel',0,0,self)
        bar.setWindowModality(Qt.WindowModal)
        bar.show()
        try:
            adjustment,samples,skipped = background(bar,lambda report:combined(
                self.paths,package,self.track,t,r,dem,sites,self.cache,report))
            los = corrected_los(v.layers['LOS ERA5 corrected (m)'],adjustment[...,None],reference)
            values = []
            for row in self.rows:
                idx = cells(v.grid,v.layers,row['lon'],row['lat'],row['radius_m'],row['min_coherence'])
                values.append(np.median(los.ravel()[idx]))
        except InterruptedError:
            return
        except Exception as exc:
            QMessageBox.warning(self,'GNSS delay correction failed',str(exc))
            return
        finally:
            bar.close()
        self.samples = samples
        self.assigned = {site[0] for site in sites}
        v.metadata['gnss_fit_sites'] = ','.join(sorted(samples))
        v.layers[ADJUSTMENT] = adjustment
        v.layers[HYBRID] = los
        self.keys.append('hybrid_m')
        receivers = coordinates(*np.array(list(samples.values())).T[:2])
        for row,value in zip(self.rows,values):
            row['hybrid_m'] = value
            point = coordinates(row['lon'],row['lat'])
            row['nearest_fit_km'] = np.linalg.norm(receivers-point,axis=1).min()
        self.table.setColumnCount(11)
        self.table.setHorizontalHeaderItem(9,QTableWidgetItem('Both cm'))
        self.table.setHorizontalHeaderItem(10,QTableWidgetItem('Error cm'))
        self.combine.setText('Remove GNSS fit')
        v.layer.addItems([ADJUSTMENT,HYBRID])
        v.layer.setCurrentText(HYBRID)
        if skipped:
            QMessageBox.information(self,'Unavailable GNSS delays','\n'.join(skipped))

    def load(self):
        view = self.viewer.plot.getViewBox().viewRange()
        radius,threshold = self.radius.value(),self.threshold.value()
        bar = QProgressDialog('Finding GNSS stations…','Cancel',0,0,self)
        bar.setWindowModality(Qt.WindowModal)
        bar.show()
        try:
            grid = self.viewer.grid
            layers = {k:v for k,v in self.viewer.layers.items() if k!=HYBRID}
            rows,skipped,periods = background(bar,lambda report:gather(
                self.paths,self.track,self.epoch,grid,layers,view,radius,threshold,self.cache,report))
        except InterruptedError:
            return
        except Exception as exc:
            QMessageBox.warning(self,'GNSS lookup failed',str(exc))
            return
        finally:
            bar.close()
        self.clear_combined()
        self.combine.setEnabled(False)
        self.table.setRowCount(0)
        self.highlight.clear()
        self.markers.clear()
        self.rows = rows
        self.save.setEnabled(bool(rows))
        self.table.setVisible(bool(rows))
        self.summary.clear()
        self.legend.clear()
        self.info.setToolTip('\n'.join(skipped))
        if not rows:
            self.info.setText(f'No usable stations • {len(skipped)} skipped. Check coverage, radius and coherence.')
            return
        dates = ' → '.join(f'{a} to {b}' for a,b in periods)
        self.info.setText(f'{dates} UTC • {len(rows)} usable, {len(skipped)} skipped • {radius} m • coherence ≥ {threshold:.2f}')
        self.periods = periods
        labels = ['Role','Site','Days A/B','Cells','GNSS cm','LOS cm','Error cm']
        if len(self.keys)>1:
            labels += ['ERA5 cm','Error cm']
        self.table.setColumnCount(len(labels))
        self.table.setHorizontalHeaderLabels(labels)
        self.table.horizontalHeader().setSectionResizeMode(0,QHeaderView.ResizeToContents)
        self.table.setRowCount(len(rows))
        self.roles = []
        for i,row in enumerate(rows):
            role = QComboBox()
            role.addItems(['Test','Reference','Exclude'])
            if self.geometry is not None:
                role.addItem('Fit')
            self.roles.append(role)
            self.table.setCellWidget(i,0,role)
            role.currentIndexChanged.connect(self.change_role)
        self.refresh()

    def refresh(self,*args):
        if not self.rows:
            return
        roles = [box.currentText() for box in self.roles]
        refs = {r['site'] for r,role in zip(self.rows,roles) if role=='Reference'}
        active = [r for r,role in zip(self.rows,roles) if role in ('Reference','Test')]
        self.combine.setEnabled(roles.count('Fit')>=3)
        mode = f'{len(refs)} references' if refs else 'Leave-one-out'
        stats = [mode,f'{roles.count("Test")} tests']
        self.records = [dict(r,role=role,window_a=str(self.periods[0][0])+'/'+str(self.periods[0][1]),
                             window_b=str(self.periods[1][0])+'/'+str(self.periods[1][1]))
                        for r,role in zip(self.rows,roles)]
        if self.geometry is not None:
            stats.append(f"{len(self.samples)} fit" if self.samples else 'Choose ≥3 Fit sites for GNSS correction')
        for row in self.records:
            row['fit_zenith_residual_m'] = self.samples.get(row['site'],(None,None,None))[2]
        for key,label in zip(self.keys,['LOS','ERA5','Both']):
            offsets,errors,rms = compare(active,refs,key)
            stats.append(f'{label} RMSE {100*rms:.2f} cm' if rms is not None else f'{label} RMSE unavailable')
            result = {r['site']:(o,e) for r,o,e in zip(active,offsets,errors)}
            for r in self.records:
                offset,error = result.get(r['site'],(np.nan,np.nan))
                r['aligned_'+key] = r[key]-offset
                r['error_'+key] = error
        if self.samples:
            far = sum(r['role']=='Test' and r['nearest_fit_km']>25 for r in self.records)
            if far:
                stats.append(f'{far} tests >25 km from fit sites')
        self.summary.setText(' • '.join(stats))
        self.summary.setWordWrap(True)
        layer = self.viewer.layer.currentText()
        label = 'Both' if layer in (HYBRID,ADJUSTMENT) else 'ERA5' if 'ERA5' in layer else 'LOS'
        self.legend.setText(f'{label} error (InSAR − GNSS)  •  '
                            'Orange positive  •  Blue negative  •  Squares reference  •  Triangles fit  •  Gray unscored')
        self.summary.setToolTip('LOS columns use GNSS datum alignment. Error = aligned InSAR − GNSS. '
                                'Without references each site is checked against all other included sites.')
        self.tips,spots = [],[]
        key = {'Both':'hybrid_m','ERA5':'era5_m','LOS':'radar_m'}[label]
        def cm(v):
            return f'{100*v:+.2f}' if np.isfinite(v) else '—'
        for i,r in enumerate(self.records):
            values = [r['site'],f"{r['days_a']}/{r['days_b']}",str(r['cells']),cm(r['gnss_m'])]
            for k in self.keys:
                values.extend([cm(r['aligned_'+k]),cm(r['error_'+k])])
            for j,value in enumerate(values,1):
                item = self.table.item(i,j)
                if item is None:
                    self.table.setItem(i,j,QTableWidgetItem(value))
                elif item.text()!=value:
                    item.setText(value)
            error = r['error_'+key]
            color = '#999999' if not np.isfinite(error) else ('#ff9944' if error>0 else '#37caff')
            tip = f"{r['site']} • {r['role']} • {key[:-2]} error {cm(error)} cm"
            if self.samples:
                tip += f" • nearest fit {r['nearest_fit_km']:.1f} km"
            self.tips.append(tip)
            spots.append(dict(pos=(r['lon'],r['lat']),data=i,brush=color,pen='k',
                              symbol={'Fit':'t','Reference':'s'}.get(r['role'],'o')))
        self.markers.setData(spots)

    def export(self):
        path = QFileDialog.getSaveFileName(self,'Save GNSS comparison','gnss.csv','CSV (*.csv)')[0]
        if path:
            try:
                with open(path,'w',newline='') as stream:
                    writer = csv.DictWriter(stream,fieldnames=list(self.records[0]))
                    writer.writeheader()
                    writer.writerows(self.records)
            except OSError as exc:
                QMessageBox.warning(self,'GNSS export failed',str(exc))
