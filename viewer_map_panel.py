"""North-up display for one geocoded InSAR result."""
from PySide6.QtCore import Qt, QRectF
from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QPushButton,
                               QComboBox, QLabel, QFileDialog, QMessageBox)
import numpy as np
import pyqtgraph as pg


class GeographicPanel(QWidget):
    def __init__(self, parent, grid, layers, metadata, gnss=None, focused=None):
        super().__init__(parent, Qt.Window)
        self.setAttribute(Qt.WA_DeleteOnClose)
        self.focused = focused
        self.setWindowTitle('Geocoded InSAR • WGS84' if focused is None else 'Focused image • WGS84')
        self.resize(920,820)
        self.grid,self.layers,self.metadata = grid,layers,metadata
        outer = QVBoxLayout(self)
        controls = QHBoxLayout()
        outer.addLayout(controls)
        self.layer = QComboBox()
        self.layer.addItems(list(layers))
        self.layer.setCurrentIndex(len(layers)-1)
        save = QPushButton('Export all bands as GeoTIFF…')
        controls.addWidget(self.layer)
        controls.addWidget(QLabel(f"EPSG:4326 • {metadata['spacing_m']} m nominal"))
        controls.addStretch()
        if focused is not None:
            orbit = QLabel(metadata['orbit'])
            orbit.setToolTip(metadata['orbit_details'])
            controls.addWidget(orbit)
            complex_save = QPushButton('Complex GeoTIFF…')
            complex_save.clicked.connect(lambda: self.export(True))
            controls.addWidget(complex_save)
            save.setText('All layers GeoTIFF…')
        controls.addWidget(save)
        self.plot = pg.PlotWidget()
        self.plot.setLabel('bottom','Longitude (°)')
        self.plot.setLabel('left','Latitude (°)')
        self.plot.setAspectLocked(True,ratio=np.cos(np.radians(grid.lat.mean())))
        outer.addWidget(self.plot,1)
        self.readout = QLabel()
        outer.addWidget(self.readout)
        self.item = pg.ImageItem(axisOrder='row-major')
        self.plot.addItem(self.item)
        self.draw()
        self.plot.autoRange()
        self.layer.currentIndexChanged.connect(self.draw)
        self.plot.scene().sigMouseMoved.connect(self.inspect)
        save.clicked.connect(self.export)
        if gnss is not None and 'LOS toward satellite (m)' in layers:
            from viewer_gnss_panel import StationPanel
            self.stations = StationPanel(self,*gnss)
            self.stations.hide()
            outer.addWidget(self.stations)
            button = QPushButton('GNSS validation')
            button.setCheckable(True)
            button.toggled.connect(self.stations.setVisible)
            controls.insertWidget(3,button)

    def draw(self):
        name = self.layer.currentText()
        self.values = self.grid.sample(self.layers[name])
        finite = self.values[np.isfinite(self.values)]
        cmap = 'viridis'
        levels = (0,1)
        if name.startswith(('Magnitude','Multilook')) and finite.size:
            low,high = np.percentile(finite,[2,98])
            levels,cmap = (low,max(high,low+.001)),'CET-L1'
        elif name.startswith('Wrapped'):
            levels,cmap = (-np.pi,np.pi),'CET-C2'
        elif name.startswith(('LOS','GNSS slant')) and finite.size:
            limit = max(.001,float(np.percentile(abs(finite),99.5)))
            levels,cmap = (-limit,limit),'CET-D1'
        elif name.startswith('Unwrapped') and finite.size:
            low,high = np.percentile(finite,[.5,99.5])
            levels = (low,max(high,low+.001))
        elif name.startswith('Component') and finite.size:
            levels = (0,max(1,finite.max()))
        self.item.setImage(self.values[::-1].copy(),autoLevels=False,levels=levels,
                           lut=pg.colormap.get(cmap).getLookupTable(nPts=256))
        x,y = self.grid.lon,self.grid.lat
        dx,dy = x[1]-x[0],y[0]-y[1]
        self.item.setRect(QRectF(x[0]-dx/2,y[-1]-dy/2,len(x)*dx,len(y)*dy))
        self.plot.setTitle(f'{name}  [{levels[0]:.3g}, {levels[1]:.3g}]')
        self.readout.setText('Hover to inspect longitude, latitude and value')

    def inspect(self, pos):
        p = self.plot.getViewBox().mapSceneToView(pos)
        x,y = self.grid.lon,self.grid.lat
        col = round((p.x()-x[0])/(x[1]-x[0]))
        row = round((p.y()-y[0])/(y[1]-y[0]))
        if 0<=col<len(x) and 0<=row<len(y):
            v = self.values[row,col]
            text = f'{v:.6g}' if np.isfinite(v) else 'No data'
            self.readout.setText(f'{x[col]:.6f}° lon  •  {y[row]:.6f}° lat  •  {self.layer.currentText()}  {text}')

    def export(self,complex_data=False):
        default = 'insar.tif' if self.focused is None else ('focused_iq.tif' if complex_data else 'focused.tif')
        layers = {'Focused I/Q':self.focused} if complex_data else self.layers
        path = QFileDialog.getSaveFileName(self,'Export geocoded layers',default,'GeoTIFF (*.tif *.tiff)')[0]
        if path:
            try:
                self.grid.save(path,layers,self.metadata)
            except Exception as exc:
                QMessageBox.warning(self,'GeoTIFF export failed',str(exc))
