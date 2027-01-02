"""Station overlays and independent LOS validation in the geocoded viewer."""
import csv

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (QWidget,QVBoxLayout,QHBoxLayout,QLabel,QComboBox,
    QTableWidget,QTableWidgetItem,QAbstractItemView,QPushButton,QFileDialog,
    QSpinBox,QDoubleSpinBox,QProgressDialog,QMessageBox,QHeaderView)

from viewer_gnss import gather,compare
from viewer_insar_panel import background


class StationPanel(QWidget):
    def __init__(self,viewer,paths,track,epoch,cache):
        super().__init__(viewer)
        self.viewer = viewer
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

    def load(self):
        view = self.viewer.plot.getViewBox().viewRange()
        radius,threshold = self.radius.value(),self.threshold.value()
        bar = QProgressDialog('Finding GNSS stations…','Cancel',0,0,self)
        bar.setWindowModality(Qt.WindowModal)
        bar.show()
        try:
            grid,layers = self.viewer.grid,self.viewer.layers
            rows,skipped,periods = background(bar,lambda report:gather(
                self.paths,self.track,self.epoch,grid,layers,view,radius,threshold,self.cache,report))
        except InterruptedError:
            return
        except Exception as exc:
            QMessageBox.warning(self,'GNSS lookup failed',str(exc))
            return
        finally:
            bar.close()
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
            self.roles.append(role)
            self.table.setCellWidget(i,0,role)
            role.currentIndexChanged.connect(self.refresh)
        self.refresh()

    def refresh(self,*args):
        if not self.rows:
            return
        roles = [box.currentText() for box in self.roles]
        refs = {r['site'] for r,role in zip(self.rows,roles) if role=='Reference'}
        active = [r for r,role in zip(self.rows,roles) if role!='Exclude']
        mode = f'{len(refs)} references' if refs else 'Leave-one-out'
        stats = [mode,f'{roles.count("Test")} tests']
        self.records = [dict(r,role=role,window_a=str(self.periods[0][0])+'/'+str(self.periods[0][1]),
                             window_b=str(self.periods[1][0])+'/'+str(self.periods[1][1]))
                        for r,role in zip(self.rows,roles)]
        for key,label in zip(self.keys,['LOS','ERA5']):
            offsets,errors,rms = compare(active,refs,key)
            stats.append(f'{label} RMSE {100*rms:.2f} cm' if rms is not None else f'{label} RMSE unavailable')
            result = {r['site']:(o,e) for r,o,e in zip(active,offsets,errors)}
            for r in self.records:
                offset,error = result.get(r['site'],(np.nan,np.nan))
                r['aligned_'+key] = r[key]-offset
                r['error_'+key] = error
        self.summary.setText(' • '.join(stats))
        self.legend.setText(f'{"ERA5" if "ERA5" in self.viewer.layer.currentText() else "LOS"} error (InSAR − GNSS)  •  '
                            'Orange positive  •  Blue negative  •  Squares reference  •  Gray unavailable or excluded')
        self.summary.setToolTip('LOS columns use GNSS datum alignment. Error = aligned InSAR − GNSS. '
                                'Without references each site is checked against all other included sites.')
        self.tips,spots = [],[]
        key = 'era5_m' if 'ERA5' in self.viewer.layer.currentText() else 'radar_m'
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
            self.tips.append(f"{r['site']} • {r['role']} • {key[:-2]} error {cm(error)} cm")
            spots.append(dict(pos=(r['lon'],r['lat']),data=i,brush=color,pen='k',
                              symbol='s' if r['role']=='Reference' else 'o'))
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
