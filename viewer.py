import sys
from pathlib import Path

import numpy as np
from PySide6.QtWidgets import (
    QApplication,
    QMainWindow,
    QWidget,
    QVBoxLayout,
    QHBoxLayout,
    QPushButton,
    QLabel,
    QFileDialog,
    QMessageBox,
    QSplitter,
)
from PySide6.QtCore import Qt
import pyqtgraph as pg


def compute_spectrogram(signal, nperseg=64, noverlap=63, nfft=256):
    """
    STFT spectrogram
    """
    signal = np.asarray(signal)
    step = nperseg - noverlap
    if step <= 0:
        raise ValueError("noverlap must be < nperseg")

    n_frames = 1 + (len(signal) - nperseg) // step
    if n_frames < 1:
        windowed = signal[:nperseg] if len(signal) >= nperseg else np.pad(
            signal, (0, nperseg - len(signal))
        )
        fft = np.fft.fftshift(np.fft.fft(windowed, n=nfft))
        spec = np.abs(fft)
        spec_db = 20 * np.log10(spec + 1e-12)
        return np.flipud(spec_db[:, np.newaxis])

    window = np.hanning(nperseg)
    spectrogram = np.empty((nfft, n_frames), dtype=np.float32)

    for i in range(n_frames):
        start = i * step
        frame = signal[start : start + nperseg] * window
        fft = np.fft.fftshift(np.fft.fft(frame, n=nfft))
        spectrogram[:, i] = np.abs(fft)

    spectrogram = 20 * np.log10(spectrogram + 1e-12)
    spectrogram = np.flipud(spectrogram)
    return spectrogram


class CF32Viewer(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("CF32 Amplitude + Spectrogram Viewer")
        self.resize(1200, 900)

        self.complex_data = None
        self.rows = 0
        self.cols = 0
        self.current_row = None

        central = QWidget()
        self.setCentralWidget(central)
        main_layout = QVBoxLayout(central)
        main_layout.setContentsMargins(6, 6, 6, 6)
        top_bar = QHBoxLayout()
        self.open_btn = QPushButton("Open .cf32 file…")
        self.open_btn.clicked.connect(self.open_file)
        top_bar.addWidget(self.open_btn)
        self.status_label = QLabel("No file loaded – left-click: row spectrogram | Ctrl+click: column spectrogram")
        self.status_label.setAlignment(Qt.AlignLeft | Qt.AlignVCenter)
        top_bar.addWidget(self.status_label, stretch=1)
        main_layout.addLayout(top_bar)
        splitter = QSplitter(Qt.Vertical)
        main_layout.addWidget(splitter, stretch=1)
        self.amp_view = pg.ImageView()
        self.amp_view.ui.histogram.gradient.loadPreset("grey")
        splitter.addWidget(self.amp_view)
        self.spec_view = pg.ImageView()
        self.spec_view.ui.histogram.gradient.loadPreset("magma")
        self.spec_view.ui.roiBtn.hide()
        self.spec_view.ui.menuBtn.hide()
        self.spec_view.getView().setAspectLocked(False)
        splitter.addWidget(self.spec_view)
        splitter.splitterMoved.connect(self._restretch_spectrogram)
        self._splitter = splitter
        splitter.setSizes([500, 380])
        self.amp_view.scene.sigMouseClicked.connect(self.on_amplitude_clicked)

    def open_file(self):
        filename, _ = QFileDialog.getOpenFileName(
            self,
            "Open CF32 file",
            "",
            "CF32 files (*.cf32);;All files (*)",
        )
        if not filename:
            return

        try:
            path = Path(filename)
            rows, cols = self.parse_shape_from_filename(path)
            data = np.fromfile(filename, dtype=np.complex64)
            expected = rows * cols
            if data.size < expected:
                raise ValueError(
                    f"File contains only {data.size} complex samples, "
                    f"but filename indicates {expected} ({rows}×{cols})"
                )
            if data.size > expected:
                data = data[:expected]

            self.complex_data = data.reshape((rows, cols))
            self.rows = rows
            self.cols = cols

            amp = np.abs(self.complex_data).astype(np.float32)
            amp_log = 20 * np.log10(amp + 1e-12)
            vmin, vmax = np.nanpercentile(amp_log, [2, 98])
            self.amp_view.setImage(amp_log.T, autoRange=True, autoLevels=False)
            self.amp_view.setLevels(vmin, vmax)

            self.status_label.setText(
                f"Loaded: {path.name}   shape=({rows}, {cols})   "
                f"Left-click: row spectrogram   Ctrl+click: column spectrogram"
            )
            self.setWindowTitle(f"CF32 Viewer – {path.name}")

            self.spec_view.clear()
            self.current_row = None

        except Exception as e:
            QMessageBox.critical(self, "Error loading file", str(e))
            self.status_label.setText(f"Error: {e}")

    def on_amplitude_clicked(self, event):
        if self.complex_data is None:
            return
        if event.button() != Qt.LeftButton:
            return

        pos = event.scenePos()
        view_box = self.amp_view.getView()
        mouse_point = view_box.mapSceneToView(pos)

        col = int(round(mouse_point.x()))
        row = int(round(mouse_point.y()))

        row = int(np.clip(row, 0, self.rows - 1))
        col = int(np.clip(col, 0, self.cols - 1))

        modifiers = event.modifiers()
        if modifiers & Qt.ControlModifier:
            self.show_column_spectrogram(row, col)
        else:
            self.show_row_spectrogram(row, col)

    def show_row_spectrogram(self, row, col):
        """Extract the complex row and display its spectrogram."""
        signal = self.complex_data[row, :]
        self.current_row = row

        nperseg = 64
        nfft = 256
        noverlap = 63
        spec = compute_spectrogram(
            signal, nperseg=nperseg, noverlap=noverlap, nfft=nfft
        )

        self.spec_view.setImage(spec.T, autoRange=False, autoLevels=True)
        img_item = self.spec_view.getImageItem()
        vb = self.spec_view.getView()
        vb.setAspectLocked(False)

        img_item.setRect(pg.QtCore.QRectF(0, 0, 1, 1))
        vb.setRange(xRange=(0, 1), yRange=(0, 1), padding=0)

        self.status_label.setText(
            f"Row {row} (clicked near col {col})   "
            f"spectrogram (dB): {spec.shape[1]} time bins × {spec.shape[0]} freq bins   "
            f"nperseg={nperseg}, nfft={nfft}, noverlap={noverlap}"
        )

        self.open_signal_analysis_window(signal, title=f"Row {row}")

    def _restretch_spectrogram(self, *args):
        """Keep the spectrogram stretched to the full panel after a resize."""
        if self.spec_view.image is None:
            return
        img_item = self.spec_view.getImageItem()
        vb = self.spec_view.getView()
        vb.setAspectLocked(False)
        img_item.setRect(pg.QtCore.QRectF(0, 0, 1, 1))
        vb.setRange(xRange=(0, 1), yRange=(0, 1), padding=0)

    def show_column_spectrogram(self, row, col):
        """Extract the complex column and display its spectrogram."""
        signal = self.complex_data[:, col]
        self.current_row = None

        nperseg = 64
        nfft = 256
        noverlap = 63
        spec = compute_spectrogram(
            signal, nperseg=nperseg, noverlap=noverlap, nfft=nfft
        )

        self.spec_view.setImage(spec.T, autoRange=False, autoLevels=True)
        img_item = self.spec_view.getImageItem()
        vb = self.spec_view.getView()
        vb.setAspectLocked(False)

        img_item.setRect(pg.QtCore.QRectF(0, 0, 1, 1))
        vb.setRange(xRange=(0, 1), yRange=(0, 1), padding=0)

        self.status_label.setText(
            f"Column {col} (clicked near row {row})   "
            f"spectrogram (dB): {spec.shape[1]} time bins × {spec.shape[0]} freq bins   "
            f"nperseg={nperseg}, nfft={nfft}, noverlap={noverlap}"
        )
        self.open_signal_analysis_window(signal, title=f"Column {col}")

    def open_signal_analysis_window(self, signal, title="Signal Analysis"):
        """Popup window with amplitude, power, wrapped phase, and unwrapped phase."""
        win = QMainWindow(self)
        win.setWindowTitle(title)
        win.resize(1000, 700)

        central = QWidget()
        win.setCentralWidget(central)
        layout = QVBoxLayout(central)

        glw = pg.GraphicsLayoutWidget()
        layout.addWidget(glw)

        t = np.arange(len(signal))

        p1 = glw.addPlot(title="Amplitude", row=0, col=0)
        p1.plot(t, signal.real, pen='b', name="Real")
        p1.plot(t, signal.imag, pen='r', name="Imag")
        p1.showGrid(x=True, y=True)
        p1.addLegend()

        power_db = 20 * np.log10(np.abs(signal) + 1e-12)
        p2 = glw.addPlot(title="Power (dB)", row=1, col=0)
        p2.plot(t, power_db, pen='g')
        p2.showGrid(x=True, y=True)

        phase = np.angle(signal)
        p3 = glw.addPlot(title="Wrapped Phase", row=2, col=0)
        p3.plot(t, phase, pen='r')
        p3.showGrid(x=True, y=True)

        unwrapped = np.unwrap(phase)
        p4 = glw.addPlot(title="Unwrapped Phase", row=3, col=0)
        p4.plot(t, unwrapped, pen='m')
        p4.showGrid(x=True, y=True)
        p4.setLabel('bottom', 'Sample')

        p2.setXLink(p1)
        p3.setXLink(p1)
        p4.setXLink(p1)

        win.show()

        if not hasattr(self, "_analysis_windows"):
            self._analysis_windows = []
        self._analysis_windows.append(win)

    @staticmethod
    def parse_shape_from_filename(path: Path):
        """Expects filename of the form: {name}_{rows}_{cols}.cf32"""
        stem = path.stem
        parts = stem.rsplit("_", 2)
        if len(parts) < 3:
            raise ValueError(
                "Filename must end with _rows_cols.cf32\n"
                f"(got: {path.name})"
            )
        try:
            rows = int(parts[-2])
            cols = int(parts[-1])
        except ValueError as exc:
            raise ValueError(
                f"Could not parse rows/cols from filename '{path.name}'"
            ) from exc
        if rows <= 0 or cols <= 0:
            raise ValueError(f"Invalid shape parsed: ({rows}, {cols})")
        return rows, cols


def main():
    QApplication.setAttribute(Qt.AA_EnableHighDpiScaling, True)
    QApplication.setAttribute(Qt.AA_UseHighDpiPixmaps, True)

    app = QApplication(sys.argv)
    app.setStyle("Fusion")

    win = CF32Viewer()
    win.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
