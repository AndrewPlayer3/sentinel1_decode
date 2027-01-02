import json
import math
import re
import sys
from tempfile import NamedTemporaryFile
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from viewer_analysis import COMPARISONS, comparison_array, MODES, display_array, point_response, spectrum
from PySide6.QtWidgets import (
    QApplication,
    QMainWindow,
    QMenu,
    QWidget,
    QVBoxLayout,
    QHBoxLayout,
    QPushButton,
    QLabel,
    QFileDialog,
    QInputDialog,
    QComboBox,
    QCheckBox,
    QDoubleSpinBox,
    QSpinBox,
    QSlider,
    QGraphicsRectItem,
    QProgressDialog,
    QProgressBar,
    QMessageBox,
)
from PySide6.QtCore import QProcess, QRectF, Qt, Signal, QTimer
import pyqtgraph as pg

WRITER = Path(__file__).resolve().parent / "bin" / (
    "s1_write.exe" if sys.platform == "win32" else "s1_write"
)
IW_SWATHS = ("IW1", "IW2", "IW3")
SWATHS = ["All Swaths", *IW_SWATHS, "S1", "S2", "S3", "S4", "S5", "S6", "S5_N", "S5_S"]


@dataclass(frozen=True)
class Axis:
    name: str
    unit: str
    start: float
    step: float

    def values(self, count):
        return self.start + self.step * np.arange(count)

    def label(self, plot, side):
        plot.getAxis(side).enableAutoSIPrefix(False)
        plot.setLabel(side, f"{self.name} ({self.unit})")


@dataclass(frozen=True)
class DopplerPolynomial:
    coefficients: tuple[float, float, float]
    reference_time_s: float
    end_time_s: float
    estimates: tuple = ()
    steering_offset_hz: float = 0.0

    @classmethod
    def from_metadata(cls, fit):
        c0, c1, c2 = fit["coefficients"]
        start, end = fit["reference_time_s"], fit["end_time_s"]
        if not all(math.isfinite(v) for v in (c0, c1, c2, start, end)) or end <= start:
            raise ValueError("Invalid Doppler centroid polynomial")
        points = []
        for e in fit.get("fine_estimates", []):
            point = (e["slant_range_time_s"], e["frequency_hz"], e["coherence"],
                     e["residual_hz"], e["weight"])
            if not all(map(math.isfinite, point)) or not 0 <= point[2] <= 1 or not 0 <= point[4] <= 1:
                raise ValueError("Invalid Doppler estimate")
            points.append(point)
        return cls((c0, c1, c2), start, end, tuple(points), fit.get("steering_offset_hz", 0.0))

    def curve(self, count):
        # Match the inclusive near/far delay grid used by get_doppler_centroid.
        delay = np.linspace(self.reference_time_s, self.end_time_s, count)
        t = delay - self.reference_time_s
        slant_km = delay * (299792458.0 / 2000)
        return slant_km, np.polynomial.polynomial.polyval(t, self.coefficients)


@dataclass(frozen=True)
class Segment:
    index: int
    row: int
    rows: int
    col: int
    cols: int
    slant: Axis
    fast: Axis
    azimuth: Axis
    swath: str
    origin_ticks: int
    doppler: DopplerPolynomial | None = None
    azimuth_spacing_m: float | None = None
    packet_time: float = 0.0

    def rect(self):
        return image_rect(self.slant, self.azimuth, self.cols, self.rows)


def image_rect(x, y, width, height):
    # ImageItem's rectangle describes pixel edges. Grid origins are sample centers.
    return QRectF(x.start - x.step / 2, y.start - y.step / 2, width * x.step, height * y.step)


def read_grid(path, expected_swath=None, expected_level=None, expected_source=None):
    sidecar = path.with_suffix(".json")
    if not sidecar.is_file():
        raise FileNotFoundError(f"Missing CF32 metadata. Expected a matching JSON file at\n{sidecar}")
    try:
        info = json.loads(sidecar.read_text(encoding="utf-8"))
        if info["schema_version"] != 1:
            raise ValueError("Unsupported metadata version")
        rows, cols = info["rows"], info["cols"]
        level = info["processing_level"]
        swath = info.get("swath", "")
        if expected_swath and (swath != expected_swath or level != expected_level
                               or info.get("source_file") != expected_source):
            raise ValueError(f"Expected {expected_swath} {expected_level} from {expected_source}")
        if level not in ("raw", "range_compressed", "azimuth_compressed", "range_doppler"):
            raise ValueError(f"Unsupported processing level {level}")
        if any(type(n) is not int or n <= 0 for n in (rows, cols)):
            raise ValueError("Invalid image dimensions")
        dims = re.search(r"_(\d+)_(\d+)$", path.stem)
        if dims and tuple(map(int, dims.groups())) != (rows, cols):
            raise ValueError("Image dimensions disagree with the CF32 filename")
        if path.stat().st_size != rows * cols * np.dtype(np.complex64).itemsize:
            raise ValueError("CF32 file size does not match the metadata dimensions")

        segments = []
        origin = 0
        offset = 0
        for g in info["segments"]:
            n, first, count = g["rows"], g["first_valid_col"], g["valid_cols"]
            if (any(type(v) is not int for v in (n, first, count, g["row_offset"]))
                    or g["row_offset"] != offset or n <= 0 or first < 0
                    or count <= 0 or first + count > cols):
                raise ValueError(f"Invalid segment bounds at row {offset}")
            spacing = g["range_spacing_m"]
            slant = Axis("Slant range", "km", (g["starting_slant_range_m"] + first * spacing) / 1000,
                         spacing / 1000)
            fast = Axis("Fast time from first valid sample", "µs", 0, 1e6 / g["range_sampling_rate_hz"])
            if level == "range_doppler":
                az = Axis("Doppler frequency", "Hz", g["first_doppler_bin_hz"], g["doppler_bin_spacing_hz"])
            else:
                # Subtract integer packet times before converting fine ticks to seconds.
                ticks = g["first_packet_coarse_time"] * 65536 + g["first_packet_fine_time"]
                if not segments:
                    origin = ticks
                start = (ticks - origin) / 65536 + g.get("azimuth_start_offset_s", 0)
                az = Axis("Azimuth time from first input pulse", "s", start, 1 / g["azimuth_sampling_rate_hz"])
            for axis in (slant, fast, az):
                if not math.isfinite(axis.start) or not math.isfinite(axis.step) or axis.step <= 0:
                    raise ValueError(f"Invalid {axis.name} grid at row {offset}")
            fit = g.get("doppler_centroid")
            doppler = DopplerPolynomial.from_metadata(fit) if fit is not None else None
            az_spacing = g.get("azimuth_spacing_m")
            if az_spacing is not None and (type(az_spacing) not in (float, int)
                                           or not math.isfinite(az_spacing) or az_spacing <= 0):
                raise ValueError(f"Invalid azimuth pixel spacing at row {offset}")
            segments.append(Segment(g["source_index"], offset, n, first, count, slant, fast, az,
                                    swath, origin, doppler, az_spacing,
                                    ticks / 65536 if level != "range_doppler" else 0.0))
            offset += n
        if offset != rows:
            raise ValueError("Segments do not cover the image")
        return level, (rows, cols), segments
    except (ValueError, KeyError, TypeError, ArithmeticError) as exc:
        raise ValueError(f"Invalid metadata in {sidecar.name} — {exc}") from exc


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
        return spec_db[:, np.newaxis]

    window = np.hanning(nperseg)
    spectrogram = np.empty((nfft, n_frames), dtype=np.float32)

    for i in range(n_frames):
        start = i * step
        frame = signal[start : start + nperseg] * window
        fft = np.fft.fftshift(np.fft.fft(frame, n=nfft))
        spectrogram[:, i] = np.abs(fft)

    spectrogram = 20 * np.log10(spectrogram + 1e-12)
    return spectrogram


def measurement_text(name, x_unit, y_unit, rect):
    return (
        f"{name}    X [{rect.left():.9g}, {rect.right():.9g}] {x_unit}    "
        f"ΔX {rect.width():.6g} {x_unit}    "
        f"Y [{rect.top():.6g}, {rect.bottom():.6g}] {y_unit}    ΔY {rect.height():.6g} {y_unit}"
    )


def half_resolution(image):
    """Average 2x2 blocks, extending the last pixel on odd-sized edges."""
    height, width = image.shape
    # Use strided slices to avoid padding or copying the full-resolution array.
    reduced = image[::2, ::2].copy()
    reduced[:, :width // 2] += image[::2, 1::2]
    reduced[:height // 2] += image[1::2, ::2]
    reduced[:height // 2, :width // 2] += image[1::2, 1::2]
    if width % 2:
        reduced[:, -1] *= 2
    if height % 2:
        reduced[-1, :] *= 2
    reduced *= 0.25
    return reduced


class SwathImage(pg.ImageItem):
    """Keep scene coordinates at full resolution regardless of the display scale."""

    def __init__(self, db):
        super().__init__(db, axisOrder="row-major", autoDownsample=False)
        self.partner = None
        self.split = None
        self.previews = []
        while max(db.shape) > 512:
            db = half_resolution(db)
            self.previews.append(pg.ImageItem(db, axisOrder="row-major", autoDownsample=False))

    def set_colors(self, levels, lut):
        for image in (self, *self.previews):
            image.setLevels(levels)
            image.setLookupTable(lut)

    def prepare_cache(self):
        # Pay the initial float-to-display conversion cost once at load time.
        for image in (self, *self.previews):
            image.render()

    def paint(self, painter, *args):
        if self.partner is None:
            return self.paint_image(painter, *args)
        if self.split is None:
            return self.partner.paint_image(painter, *args)
        self.paint_image(painter, *args)
        painter.save()
        x = self.mapFromScene(self.split.mapToScene(pg.Point(0, 0))).x()
        rect = self.boundingRect()
        if x < rect.right():
            rect.setLeft(max(rect.left(), x))
            painter.setClipRect(rect, Qt.IntersectClip)
            self.partner.paint_image(painter, *args)
        painter.restore()

    def paint_image(self, painter, *args):
        transform = painter.deviceTransform()
        scale = max(abs(transform.m11()), abs(transform.m22()))
        if scale <= 0:
            return
        level = min(len(self.previews), math.floor(-math.log2(scale)))
        if level <= 0:
            return super().paint(painter, *args)

        # Clip the padded edge rather than stretching odd dimensions.
        painter.save()
        painter.setClipRect(self.boundingRect(), Qt.IntersectClip)
        painter.scale(2 ** level, 2 ** level)
        self.previews[level - 1].paint(painter, *args)
        painter.restore()


class MeasurementViewBox(pg.ViewBox):
    measured = Signal(QRectF)
    finished = Signal(QRectF)
    target_mode = False

    def __init__(self):
        super().__init__()
        self.measure_mode = False
        self.anchor = None
        self.measurement_enabled = True
        self.box = QGraphicsRectItem()
        self.box.setPen(pg.mkPen("#ffcd55", width=2))
        self.box.setBrush(pg.mkBrush(255, 205, 85, 45))
        self.box.setAcceptedMouseButtons(Qt.NoButton)
        self.box.setZValue(100)
        self.box.hide()
        self.addItem(self.box, ignoreBounds=True)

    def set_measure_mode(self, enabled):
        self.measure_mode = enabled

    def set_zoom_mode(self, enabled):
        self.setMouseMode(self.RectMode if enabled else self.PanMode)

    def showAxRect(self, ax, **kwargs):
        # Fill the plot with exactly the selected range, including reverse drags.
        if not ax.normalized().isEmpty():
            kwargs.setdefault("padding", 0)
            super().showAxRect(ax, **kwargs)

    def mouseDragEvent(self, event, axis=None):
        if event.isStart() and axis is None and event.button() == Qt.LeftButton:
            if self.measurement_enabled and (self.measure_mode or self.target_mode or event.modifiers() & Qt.ShiftModifier):
                self.anchor = self.mapSceneToView(event.buttonDownScenePos())
        if self.anchor is None:
            return super().mouseDragEvent(event, axis=axis)

        event.accept()
        end = self.mapSceneToView(event.scenePos())
        rect = QRectF(self.anchor, end).normalized()
        self.box.setRect(rect)
        self.box.show()
        self.measured.emit(rect)
        if event.isFinish():
            self.anchor = None
            if self.target_mode:
                self.finished.emit(rect)


@dataclass
class SwathJob:
    swath: str
    output: Path
    saved: Path | None = None


WINDOW_DEFAULTS = {"range": 0.75, "azimuth": 0.80}


def write_swath_tiff(path, data, levels, progress):
    """Stream a complete swath, with increasing azimuth upwards as in the viewer."""
    import tifffile

    rows, cols = data.shape
    dtype = np.dtype("float32" if levels is None else "uint8")
    strip = min(rows, max(1, (4 * 1024 * 1024) // (4 * cols)))

    def strips():
        for start in range(0, rows, strip):
            progress(start)
            db = np.abs(data[::-1][start:start + strip])
            db += 1e-12
            np.log10(db, out=db)
            db *= 20
            if levels is not None:
                low, high = levels
                db -= low
                db *= 255 / max(high - low, 1e-12)
                np.clip(db, 0, 255, out=db)
                np.rint(db, out=db)
            yield db.astype(dtype, copy=False).tobytes()

    # Publish only a complete file, even when canceling an overwrite.
    with NamedTemporaryFile(dir=path.parent, suffix=".tif", delete=False) as tmp:
        staging = Path(tmp.name)
    try:
        tifffile.imwrite(staging, strips(), shape=data.shape, dtype=dtype,
                         rowsperstrip=strip, photometric="minisblack", metadata=None,
                         bigtiff=data.size * dtype.itemsize >= 2**32 - 2**25)
        progress(rows)
        staging.replace(path)
    finally:
        staging.unlink(missing_ok=True)


class ProcessingSettings(QWidget):
    def __init__(self):
        super().__init__()
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        layout = QHBoxLayout()
        outer.addLayout(layout)
        self.windows = {}
        for axis in WINDOW_DEFAULTS:
            enabled = QCheckBox(f"{axis.title()} window")
            enabled.setChecked(True)
            alpha = QDoubleSpinBox()
            alpha.setDecimals(4)
            alpha.setRange(0.5, 1)
            alpha.setSingleStep(0.01)
            alpha.setValue(WINDOW_DEFAULTS[axis])
            alpha.setToolTip("Coefficient: 0.5 Hann, 0.54 Hamming, 1 rectangular")
            enabled.toggled.connect(alpha.setEnabled)
            layout.addWidget(enabled)
            layout.addWidget(alpha)
            self.windows[axis] = enabled, alpha
        layout.addWidget(QLabel("TOPSAR Doppler bandwidth"))
        self.bandwidth = QDoubleSpinBox()
        self.bandwidth.setRange(0.01, 99999)
        self.bandwidth.setValue(330)
        self.bandwidth.setSuffix(" Hz")
        self.bandwidth.setToolTip("Must be below the input PRF")
        layout.addWidget(self.bandwidth)
        self.compensate_delay = QCheckBox("Correct instrument delay")
        self.compensate_delay.setToolTip(
            "Advance compressed echoes using the measured calibration delay. Requires valid calibration pulses.")
        layout.addWidget(self.compensate_delay)
        layout.addStretch()
        reset = QPushButton("Defaults")
        reset.clicked.connect(self.reset)
        layout.addWidget(reset)
        mapping = QHBoxLayout()
        outer.addLayout(mapping)
        self.auto_geocode = QCheckBox("Geocode after focusing")
        self.auto_geocode.setToolTip("Automatically retrieve orbit and terrain data after Azimuth Compress")
        mapping.addWidget(self.auto_geocode)
        mapping.addWidget(QLabel("Focused map spacing"))
        self.map_spacing = QSpinBox()
        self.map_spacing.setRange(5,2000)
        self.map_spacing.setSuffix(" m")
        self.map_spacing.setValue(90)
        self.map_spacing.setSingleStep(10)
        mapping.addWidget(self.map_spacing)
        self.terrain_export = QCheckBox("Export power + RTC GeoTIFF")
        self.terrain_export.setToolTip("Stream a two-band map to disk. Automatic at 30 m and finer.")
        mapping.addWidget(self.terrain_export)
        mapping.addStretch()

    def reset(self):
        for axis, (enabled, alpha) in self.windows.items():
            enabled.setChecked(True)
            alpha.setValue(WINDOW_DEFAULTS[axis])
        self.bandwidth.setValue(330)
        self.compensate_delay.setChecked(False)
        self.auto_geocode.setChecked(False)
        self.terrain_export.setChecked(False)
        self.map_spacing.setValue(90)

    def arguments(self, level, swath):
        args = []
        if level == "raw":
            return args
        for axis, (enabled, alpha) in self.windows.items():
            if axis == "azimuth" and level != "azimuth_compressed":
                continue
            if not enabled.isChecked():
                args.append(f"--no-{axis}-window")
            else:
                args.extend([f"--{axis}-window", str(alpha.value())])
        if self.compensate_delay.isChecked():
            args.append("--compensate-instrument-delay")
        if level == "azimuth_compressed" and swath in IW_SWATHS:
            args.extend(["--doppler-bandwidth", str(self.bandwidth.value())])
        return args


class WaterfallStream:
    """Index valid samples in acquisition order without flattening a whole swath."""

    def __init__(self, data, segments):
        self.data = data
        self.segments = segments
        self.first = segments[0].row
        self.stop = segments[-1].row + segments[-1].rows
        self.dt_us = segments[0].fast.step
        self.offsets = [0]
        for seg in segments:
            self.offsets.append(self.offsets[-1] + seg.rows * seg.cols)

    def offset(self, row):
        if row == self.stop:
            return self.offsets[-1]
        for seg, base in zip(self.segments, self.offsets):
            if seg.row <= row < seg.row + seg.rows:
                return base + (row - seg.row) * seg.cols
        raise IndexError("Row outside waterfall stream")

    def samples(self, start, stop):
        # Only the outer ends of the stream need padding. Even an FFT that
        # straddles a burst boundary sees the next valid complex sample.
        signal = np.zeros(stop - start, dtype=np.complex64)
        for seg, base, end in zip(self.segments, self.offsets, self.offsets[1:]):
            lo, hi = max(start, base), min(stop, end)
            if hi <= lo:
                continue
            first, skip = divmod(lo - base, seg.cols)
            last = (hi - base + seg.cols - 1) // seg.cols
            block = self.data[seg.row + first:seg.row + last, seg.col:seg.col + seg.cols]
            signal[lo-start:hi-start] = block.ravel()[skip:skip + hi - lo]
        return signal

    def spectrum(self, row, count, bins):
        # Anchor the hop grid to the stream, so revisiting a row gives the
        # same FFT frames regardless of which page contains it.
        hop = bins // 4
        start = self.offset(row)
        stop = self.offset(min(self.stop, row + count))
        first = start // hop * hop
        last = (stop + hop - 1) // hop * hop
        signal = self.samples(first - bins // 2, last + bins // 2)
        frames = np.lib.stride_tricks.sliding_window_view(signal, bins)[::hop]
        window = np.hanning(bins).astype(np.float32)
        result = np.empty(frames.shape, dtype=np.float32)
        for i in range(0, len(frames), 512):
            fft = np.fft.fft(frames[i:i + 512] * window, axis=1)
            result[i:i + 512] = np.fft.fftshift(np.abs(fft), axes=1)
        result += 1e-12
        np.log10(result, out=result)
        result *= 20
        freq = Axis("Range frequency", "MHz", -0.5 / self.dt_us, 1 / (bins * self.dt_us))
        time = Axis("Gapless sample time", "ms", first * self.dt_us / 1000, hop * self.dt_us / 1000)
        return result, freq, time


class WaterfallPanel(QWidget):
    def __init__(self, stream, row, controls):
        super().__init__()
        self.stream = stream
        measure, clear, zoom, reset, self.readout = controls
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        bar = QHBoxLayout()
        layout.addLayout(bar)
        self.play = QPushButton("Play")
        self.play.setCheckable(True)
        bar.addWidget(self.play)
        bar.addWidget(QLabel("First row"))
        self.row = QSpinBox()
        self.row.setKeyboardTracking(False)
        self.row.setRange(stream.first, stream.stop - 1)
        self.row.setValue(row)
        bar.addWidget(self.row)
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setRange(stream.first, stream.stop - 1)
        self.slider.setValue(row)
        bar.addWidget(self.slider, 1)
        bar.addWidget(QLabel("Lines"))
        self.count = QSpinBox()
        self.count.setRange(1, min(32, stream.stop - stream.first))
        self.count.setValue(4)
        bar.addWidget(self.count)
        bar.addWidget(QLabel("FFT bins"))
        self.bins = QComboBox()
        self.bins.addItems(["64", "128", "256", "512", "1024", "2048"])
        self.bins.setCurrentText("256")
        bar.addWidget(self.bins)
        self.info = QLabel()
        layout.addWidget(self.info)
        graphics = pg.GraphicsLayoutWidget()
        layout.addWidget(graphics)
        self.box = MeasurementViewBox()
        self.box.invertY(True)
        self.plot = graphics.addPlot(viewBox=self.box)
        self.image = pg.ImageItem(axisOrder="row-major", autoDownsample=True)
        self.plot.addItem(self.image)
        self.hist = pg.HistogramLUTItem(image=self.image)
        self.hist.gradient.loadPreset("magma")
        self.hist.axis.setLabel("Magnitude (dB)")
        graphics.addItem(self.hist)
        self.timer = QTimer(self)
        self.timer.setInterval(125)
        self.setup_playback(layout, graphics)
        self.timer.timeout.connect(self.advance)
        self.play.toggled.connect(self.toggle_play)
        self.slider.valueChanged.connect(self.row.setValue)
        self.row.valueChanged.connect(self.slider.setValue)
        self.row.valueChanged.connect(self.refresh)
        self.count.valueChanged.connect(self.refresh)
        self.bins.currentIndexChanged.connect(lambda: self.refresh(rescale=True))
        measure.toggled.connect(self.box.set_measure_mode)
        zoom.toggled.connect(self.box.set_zoom_mode)
        clear.clicked.connect(self.clear_box)
        reset.clicked.connect(self.reset_view)
        self.box.measured.connect(self.measured)
        self.refresh(rescale=True)

    def setup_playback(self, layout, graphics):
        tools = QHBoxLayout()
        layout.insertLayout(1, tools)
        self.reverse = QCheckBox("Reverse")
        self.speed = QComboBox()
        self.speed.addItems(["1", "2", "4", "8", "16", "32"])
        self.speed.setCurrentText("8")
        self.speed.currentTextChanged.connect(lambda value: self.timer.setInterval(round(1000/int(value))))
        self.markers = QCheckBox("Row boundaries")
        self.markers.toggled.connect(self.draw_markers)
        self.lines = []
        self.average = QCheckBox("Mean power")
        self.average.setToolTip("Average power across the visible rows in each frequency bin")
        self.hold = QCheckBox("Max hold")
        self.hold.setToolTip("Keep the strongest value seen in each bin until reset")
        self.reset_peak = QPushButton("Reset peak")
        self.reset_peak.clicked.connect(self.clear_peak)
        for widget in (self.reverse, self.speed, QLabel("rows/s"), self.markers,
                       self.average, self.hold, self.reset_peak):
            tools.addWidget(widget)
        tools.addStretch()
        listen = QPushButton("Listen")
        listen.setToolTip("Preview visible I samples at 48 kHz for up to three seconds")
        listen.clicked.connect(self.listen)
        tools.addWidget(listen)
        self.trace = graphics.addPlot(row=1, col=0)
        graphics.ci.layout.setRowStretchFactor(0, 4)
        self.trace.setMaximumHeight(165)
        self.trace.setXLink(self.plot)
        self.trace.setMouseEnabled(x=False, y=False)
        self.trace.setLabel("left", "Power (dB)")
        self.trace.setLabel("bottom", "Range frequency (MHz)")
        self.trace.showGrid(x=True, y=True, alpha=.25)
        self.trace.addLegend(offset=(6, 4), colCount=2)
        self.mean_curve = self.trace.plot(pen="#50e1ef", name="Mean")
        self.peak_curve = self.trace.plot(pen="#ffbd54", name="Max")
        self.peak = None
        self.average.toggled.connect(self.update_traces)
        self.hold.toggled.connect(self.clear_peak)
        self.addAction("Play or pause", "Space", self.play.toggle)
        self.play.setToolTip("Play or pause (Space)")

    def listen(self):
        self.play.setChecked(False)
        start = self.stream.offset(self.row.value())
        end = self.stream.offset(min(self.stream.stop, self.row.value()+self.count.value()))
        samples = self.stream.samples(start, min(end, start+144000)).real.astype(float)
        samples *= 5000 / max(abs(samples).max(), 1e-12)
        # The conda macOS Qt build may omit its Multimedia runtime.
        if sys.platform == "darwin":
            import wave
            from PySide6.QtCore import QTemporaryDir
            if not hasattr(self, "player"):
                self.audio_dir = QTemporaryDir()
                self.player = QProcess(self)
                self.player.errorOccurred.connect(lambda _: QMessageBox.warning(
                    self, "Audio", self.player.errorString()))
            if self.player.state() != QProcess.NotRunning:
                return
            if not self.audio_dir.isValid():
                QMessageBox.warning(self, "Audio", "Could not create an audio preview folder.")
                return
            path = self.audio_dir.filePath("preview.wav")
            try:
                with wave.open(path, "wb") as output:
                    output.setparams((1, 2, 48000, 0, "NONE", ""))
                    output.writeframes(samples.astype("<i2").tobytes())
            except OSError as exc:
                QMessageBox.warning(self, "Audio", str(exc))
                return
            self.player.start("/usr/bin/afplay", [path])
            return
        try:
            from PySide6.QtMultimedia import QAudioFormat, QAudioSink, QMediaDevices
            from PySide6.QtCore import QBuffer, QIODevice
        except ImportError:
            QMessageBox.warning(self, "Audio", "Install PySide6 QtMultimedia to preview samples.")
            return
        if hasattr(self, "audio"):
            self.audio.stop()
            self.audio.deleteLater()
        fmt = QAudioFormat()
        fmt.setSampleRate(48000)
        fmt.setChannelCount(1)
        fmt.setSampleFormat(QAudioFormat.Int16)
        device = QMediaDevices.defaultAudioOutput()
        if device.isNull() or not device.isFormatSupported(fmt):
            QMessageBox.warning(self, "Audio", "No 48 kHz mono output is available.")
            return
        self.audio = QAudioSink(device, fmt, self)
        self.buffer = QBuffer(self.audio)
        self.buffer.setData(samples.astype(np.int16).tobytes())
        self.buffer.open(QIODevice.ReadOnly)
        self.audio.start(self.buffer)

    def clear_peak(self):
        self.peak = None
        self.update_traces()

    def update_traces(self):
        mean, hold = self.average.isChecked(), self.hold.isChecked()
        self.trace.setVisible(mean or hold)
        self.plot.showAxis("bottom", not (mean or hold))
        self.reset_peak.setEnabled(hold)
        self.mean_curve.setVisible(mean)
        self.peak_curve.setVisible(hold)
        db = self.image.image
        if mean:
            # Average linear power in each frequency bin without overflowing CF32.
            peak = db.max(axis=0)
            power = np.mean(10 ** ((db-peak)/10), axis=0)
            self.mean_curve.setData(self.frequencies, peak + 10*np.log10(power))
        if hold:
            peak = db.max(axis=0)
            self.peak = peak if self.peak is None else np.maximum(self.peak, peak)
            self.peak_curve.setData(self.frequencies, self.peak)
        if mean or hold:
            self.trace.enableAutoRange(axis="y")

    def draw_markers(self):
        for item in self.lines:
            self.plot.removeItem(item)
        self.lines.clear()
        if self.markers.isChecked():
            start = self.row.value()
            for row in range(start+1, min(start+self.count.value(), self.stream.stop)):
                ms = self.stream.offset(row)*self.stream.dt_us/1000
                line = pg.InfiniteLine(ms, angle=0, pen=pg.mkPen("#9ee9ee", style=Qt.DashLine),
                                       label=str(row), labelOpts={"position": .95})
                self.plot.addItem(line, ignoreBounds=True)
                self.lines.append(line)

    def clear_box(self):
        self.box.box.hide()
        self.readout.clear()

    def measured(self, rect):
        self.play.setChecked(False)
        self.readout.setText(measurement_text("Waterfall", "MHz", "ms", rect))

    def toggle_play(self, playing):
        self.play.setText("Pause" if playing else "Play")
        if playing:
            if self.reverse.isChecked():
                if self.row.value() == self.stream.first:
                    self.row.setValue(max(self.stream.first, self.stream.stop-self.count.value()))
            elif self.row.value() + self.count.value() >= self.stream.stop:
                self.row.setValue(self.stream.first)
            self.timer.start()
        else:
            self.timer.stop()

    def advance(self):
        if self.reverse.isChecked():
            if self.row.value() == self.stream.first:
                self.play.setChecked(False)
            else:
                self.row.stepDown()
        elif self.row.value() + self.count.value() >= self.stream.stop:
            self.play.setChecked(False)
        else:
            self.row.stepUp()

    def reset_view(self):
        self.box.setRange(rect=self.bounds, padding=0)

    def refresh(self, *_, rescale=False):
        self.clear_box()
        row = self.row.value()
        end = min(row + self.count.value(), self.stream.stop)
        bins = int(self.bins.currentText())
        db, freq, time = self.stream.spectrum(row, end - row, bins)
        self.image.setImage(db, autoLevels=False)
        self.image.setRect(image_rect(freq, time, bins, len(db)))
        self.frequencies = freq.values(bins)
        if rescale:
            self.peak = None
            lo, hi = np.percentile(db, [2, 99.8])
            self.hist.setLevels(lo, max(hi, lo + 1))
        freq.label(self.plot, "bottom")
        time.label(self.plot, "left")
        start_ms = self.stream.offset(row) * self.stream.dt_us / 1000
        end_ms = self.stream.offset(end) * self.stream.dt_us / 1000
        self.bounds = QRectF(freq.start - freq.step / 2, start_ms, bins * freq.step, end_ms - start_ms)
        self.reset_view()
        self.draw_markers()
        self.update_traces()
        self.info.setText(f"Rows {row}–{end - 1}   •   {1/self.stream.dt_us:.4g} MS/s   •   "
                          "Hann, 75% overlap   •   Time runs downwards with acquisition gaps removed.")


class CF32Viewer(QMainWindow):
    def __init__(self, comparison=None):
        super().__init__()
        self.setWindowTitle("CF32 Amplitude Viewer")
        self.resize(1200, 900)

        self.comparison = comparison
        self.swath_data = {}
        self.jobs = []
        self.current_row = None
        self.current_swath = None

        central = QWidget()
        self.setCentralWidget(central)
        main_layout = QVBoxLayout(central)
        main_layout.setContentsMargins(6, 6, 6, 6)
        top_bar = QHBoxLayout()
        self.open_btn = QPushButton("Open .cf32 file…")
        self.open_btn.clicked.connect(self.open_file)
        top_bar.addWidget(self.open_btn)
        self.compare_btn = QPushButton("Compare")
        self.compare_btn.setToolTip("Compare CF32 files or register a Sentinel-1 SLC measurement TIFF to a focused CF32")
        self.compare_btn.clicked.connect(self.compare_files)
        top_bar.addWidget(self.compare_btn)
        self.process_menu = QMenu("Process", self)
        self.process_btn = QPushButton("Process DAT")
        self.process_btn.setMenu(self.process_menu)
        self.process_btn.setVisible(comparison is None)
        top_bar.addWidget(self.process_btn)
        self.process_actions = []
        for label, level in [
            ("Raw", "raw"),
            ("Range Compress", "range_compressed"),
            ("Azimuth Compress", "azimuth_compressed"),
        ]:
            action = self.process_menu.addAction(label)
            action.triggered.connect(lambda checked=False, level=level: self.process_dat(level))
            action.setShortcut(f"Ctrl+{len(self.process_actions)+1}")
            self.process_actions.append(action)
        self.settings = ProcessingSettings()
        self.settings.hide()
        self.settings_btn = QPushButton("Processing settings")
        self.settings_btn.setCheckable(True)
        self.settings_btn.toggled.connect(self.settings.setVisible)
        top_bar.addWidget(self.settings_btn)
        if comparison is not None:
            for button in (self.open_btn, self.compare_btn, self.settings_btn):
                button.hide()
        self.doppler_btn = QPushButton("Plot Doppler")
        self.doppler_btn.clicked.connect(self.plot_doppler)
        self.doppler_btn.setEnabled(False)
        self.doppler_btn.setToolTip("Requires IW azimuth compression with saved Doppler coefficients")

        self.clear_btn = QPushButton("Clear")
        self.clear_btn.setToolTip("Unload all data and close analysis and comparison windows")
        self.clear_btn.clicked.connect(self.clear_data)
        self.clear_btn.setVisible(comparison is None)
        top_bar.addWidget(self.clear_btn)
        tools = QHBoxLayout()
        self.save_btn = QPushButton("Save as TIFF")
        self.save_btn.setToolTip("Export each visible swath at full resolution, including all its segments")
        self.save_btn.setEnabled(False)
        self.save_btn.clicked.connect(self.save_tiff)
        top_bar.addWidget(self.save_btn)
        self.tiff_format = QComboBox()
        self.tiff_format.addItems(["8-bit grayscale", "32-bit dB"])
        self.tiff_format.setToolTip("TIFF export format")
        self.tiff_format.setMinimumContentsLength(12)
        self.tiff_format.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        top_bar.addWidget(self.tiff_format)
        self.waterfall_btn = QPushButton("Waterfall")
        self.waterfall_btn.setToolTip("Join consecutive azimuth lines and plot frequency against gapless sample time")
        self.waterfall_btn.setEnabled(False)
        self.waterfall_btn.clicked.connect(self.show_waterfall)
        top_bar.addStretch()
        top_bar.addWidget(self.doppler_btn)
        top_bar.addWidget(self.waterfall_btn)
        self.geocode_btn = QPushButton("Geocode")
        self.geocode_btn.setToolTip("Map visible focused segments with automatic orbits and DEM. Set spacing in Processing settings.")
        self.geocode_btn.setEnabled(False)
        self.geocode_btn.setVisible(comparison is None)
        self.geocode_btn.clicked.connect(self.geocode_image)
        tools.addWidget(self.geocode_btn)
        tools.addStretch()
        self.measure_btn = QPushButton("Measure")
        self.measure_btn.setCheckable(True)
        self.measure_btn.setToolTip("Drag a box on the image, or Shift-drag anytime")
        tools.addWidget(self.measure_btn)
        self.clear_box_btn = QPushButton("Clear box")
        self.clear_box_btn.clicked.connect(self.clear_measurement)
        tools.addWidget(self.clear_box_btn)
        self.segment_picker = QComboBox()
        self.segment_picker.hide()
        self.segment_picker.currentIndexChanged.connect(self.select_segment)
        tools.insertWidget(0, self.segment_picker)
        self.tiles = []
        self.swath_bounds = {}
        main_layout.addLayout(top_bar)
        main_layout.addWidget(self.settings)
        main_layout.addLayout(tools)
        self.pending_output = b""
        self.processing_bar = QProgressBar()
        self.processing_bar.setFixedWidth(185)
        self.processing_bar.hide()
        self.statusBar().addPermanentWidget(self.processing_bar)
        self.writer = QProcess(self)
        self.writer.setProcessChannelMode(QProcess.MergedChannels)
        self.writer.readyReadStandardOutput.connect(self.read_writer_output)
        self.writer.finished.connect(self.processing_finished)
        self.writer.errorOccurred.connect(self.writer_error)
        self.status_label = QLabel("No file loaded – left-click: row spectrogram | Shift+click: column spectrogram")
        self.status_label.setWordWrap(True)
        self.status_label.setAlignment(Qt.AlignLeft | Qt.AlignVCenter)
        main_layout.addWidget(self.status_label)
        self.measurement = QLabel("Shift-drag on the image to measure.")
        self.measurement.setWordWrap(True)
        self.measurement.setTextInteractionFlags(Qt.TextSelectableByMouse)
        main_layout.addWidget(self.measurement)
        box = MeasurementViewBox()
        box.measurement_enabled = False
        self.measure_btn.toggled.connect(box.set_measure_mode)
        box.measured.connect(self.show_measurement)
        self.amp_view = pg.ImageView(view=pg.PlotItem(viewBox=box))
        self.amp_view.ui.histogram.gradient.loadPreset("grey")
        self.amp_view.ui.histogram.axis.setLabel("Magnitude (dB)")
        self.amp_view.ui.roiBtn.hide()
        self.amp_view.ui.menuBtn.hide()
        box.setAspectLocked(False)
        box.invertY(False)
        box.sigXRangeChanged.connect(self.update_swath_labels)
        top = self.amp_view.getView().getAxis("top")
        top.setStyle(tickLength=0, tickTextOffset=6)
        top.setTextPen("#e6edf5")
        top.enableAutoSIPrefix(False)
        main_layout.addWidget(self.amp_view, stretch=1)
        # Use a sampled overview for the shared histogram. Each burst has its own transform.
        self.amp_view.getImageItem().hide()
        hist = self.amp_view.ui.histogram
        hist.sigLevelsChanged.connect(self.sync_tiles)
        hist.sigLookupTableChanged.connect(self.sync_tiles)
        self.amp_view.scene.sigMouseClicked.connect(self.on_amplitude_clicked)

        self.setup_tools(box, tools)
        box.sigRangeChanged.connect(self.position_bursts)
        self.waterfalls = []
        top_bar.addWidget(self.spectrum_btn)
        if comparison is not None:
            self.mode.setMinimumContentsLength(12)
            self.mode.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)

    def draw_bursts(self):
        plot = self.amp_view.getView()
        for item in self.burst_items:
            plot.removeItem(item)
        self.burst_items.clear()
        self.burst_labels.clear()
        if not self.bursts.isChecked():
            return

        def add(item, z):
            item.setZValue(z)
            item.setAcceptedMouseButtons(Qt.NoButton)
            plot.addItem(item, ignoreBounds=True)
            self.burst_items.append(item)

        def shade(rect, color):
            item = QGraphicsRectItem(rect)
            item.setPen(pg.mkPen(None))
            item.setBrush(pg.mkBrush(*color))
            add(item, 11)

        previous = []
        for seg, tile in self.tiles:
            if not tile.isVisible():
                continue
            rect = seg.rect().translated(0, -self.image_origin)
            frame = QGraphicsRectItem(rect)
            frame.setPen(pg.mkPen("#57dfec", style=Qt.DashLine))
            add(frame, 12)
            name = "Burst" if seg.swath in IW_SWATHS else "Block"
            label = pg.TextItem(f"{seg.swath} {name} {seg.index}", color="#b9faff",
                                fill=pg.mkBrush(0, 20, 26, 195), anchor=(0, 0))
            label.setPos(rect.left(), rect.bottom())
            add(label, 13)
            self.burst_labels.append((label, rect))
            for other in previous:
                overlap = other.intersected(rect)
                if not overlap.isEmpty():
                    shade(overlap, (255, 177, 44, 70))
            previous.append(rect)
            trailing = self.swath_data[seg.swath].shape[1] - seg.col - seg.cols
            for x, n in ((rect.left()-seg.col*seg.slant.step, seg.col), (rect.right(), trailing)):
                if n:
                    shade(QRectF(x, rect.top(), n*seg.slant.step, rect.height()), (234, 72, 122, 95))

        self.position_bursts()

    def position_bursts(self, *_):
        if not self.burst_labels:
            return
        box = self.amp_view.getView().vb
        view = box.viewRect()
        dx, dy = box.viewPixelSize()
        for label, bounds in self.burst_labels:
            visible = view.intersected(bounds)
            label.setVisible(visible.width() > 95*abs(dx) and visible.height() > 20*abs(dy))
            if label.isVisible():
                label.setPos(visible.left(), visible.bottom())

    def follow_waterfall(self, stream, marker, row):
        for seg, tile in self.tiles:
            if tile.isVisible() and any(seg is s for s in stream.segments) and seg.row <= row < seg.row+seg.rows:
                y = seg.azimuth.start + (row-seg.row)*seg.azimuth.step - self.image_origin
                bounds = seg.rect()
                marker.setData([bounds.left(), bounds.right()], [y, y])
                return
        marker.clear()

    def setup_tools(self, box, tools):
        self.burst_items = []
        self.burst_labels = []
        self.bursts = QCheckBox("Bursts")
        self.bursts.setToolTip("B • Cyan outlines valid samples • amber overlap • pink padding")
        self.bursts.toggled.connect(self.draw_bursts)
        self.bursts.setEnabled(False)
        tools.insertWidget(1, self.bursts)
        self.mode = QComboBox()
        self.mode.addItems(MODES)
        self.mode.currentTextChanged.connect(self.change_mode)
        tools.insertWidget(0, self.mode)
        self.zoom_btn = QPushButton("Zoom box")
        self.zoom_btn.setCheckable(True)
        self.zoom_btn.toggled.connect(box.set_zoom_mode)
        self.reset_btn = QPushButton("Fit")
        self.reset_btn.clicked.connect(self.fit_image)
        self.target_btn = QPushButton("Point target")
        self.target_btn.setEnabled(False)
        self.target_btn.setCheckable(True)
        self.target_btn.setToolTip("Drag around an isolated focused target to measure IRW, PSLR and ISLR")
        box.finished.connect(self.inspect_target)
        self.target_btn.toggled.connect(self.toggle_target)
        for button in (self.measure_btn, self.zoom_btn, self.target_btn):
            button.toggled.connect(lambda on, b=button: self.choose_tool(b) if on else None)
        tools.addWidget(self.zoom_btn)
        tools.addWidget(self.reset_btn)
        tools.addWidget(self.target_btn)
        self.spectrum_btn = QPushButton("Spectrum")
        self.spectrum_btn.setEnabled(False)
        self.spectrum_btn.setToolTip("Transform the measurement box or visible area of one segment")
        spectra = QMenu(self.spectrum_btn)
        for label, axes in (("Range", (1,)), ("Azimuth", (0,)), ("2D", (0, 1))):
            spectra.addAction(label, lambda checked=False, a=axes: self.show_spectrum(a))
        self.spectrum_btn.setMenu(spectra)
        self.spectra = spectra
        spectra.setTitle("Spectrum")
        self.pinned = False
        self.cursor_lines = []
        for angle in (0, 90):
            line = pg.InfiniteLine(angle=angle, movable=False, pen=pg.mkPen("#60dce5", width=1))
            line.setAcceptedMouseButtons(Qt.NoButton)
            line.setZValue(90)
            line.hide()
            box.addItem(line, ignoreBounds=True)
            self.cursor_lines.append(line)
        self.pixel = QLabel()
        self.pixel.setWordWrap(True)
        self.pixel.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.pixel.setMinimumHeight(2*self.pixel.fontMetrics().height()+4)
        self.pixel.setMaximumHeight(3*self.pixel.fontMetrics().height()+8)
        self.centralWidget().layout().addWidget(self.pixel)
        self.amp_view.scene.sigMouseMoved.connect(self.hover_pixel)
        if self.comparison is None:
            self.create_menus()

    def create_menus(self):
        def command(menu, button, key):
            action = menu.addAction(button.text())
            action.setShortcut(key)
            action.triggered.connect(button.click)
            action.setCheckable(button.isCheckable())
            button.toggled.connect(action.setChecked)
            menu.aboutToShow.connect(lambda: action.setEnabled(button.isEnabled()))
            # The button owns the enabled state, including changes after a menu closes.
            menu.aboutToHide.connect(lambda: action.setEnabled(True))

        bar = self.menuBar()
        file = bar.addMenu("&File")
        for button, key in zip((self.open_btn, self.compare_btn, self.save_btn, self.clear_btn),
                               ("Ctrl+O", "Ctrl+Shift+O", "Ctrl+S", "Ctrl+Shift+L")):
            command(file, button, key)
        self.auto_register = file.addAction("Auto-register focused CF32 pairs")
        self.auto_register.setCheckable(True)
        self.auto_register.setChecked(True)
        bar.addMenu(self.process_menu)
        command(self.process_menu, self.settings_btn, "Ctrl+,")
        view = bar.addMenu("&View")
        command(view, self.bursts, "B")
        command(view, self.zoom_btn, "Z")
        command(view, self.reset_btn, "F")
        view.addAction("Full screen", lambda: self.showNormal() if self.isFullScreen()
                       else self.showFullScreen()).setShortcut("F11")
        view.addSeparator()
        for i, name in enumerate(MODES):
            action = view.addAction(name)
            action.setShortcut(str(i+1))
            action.triggered.connect(lambda checked=False, idx=i: self.mode.setCurrentIndex(idx))
        analysis = bar.addMenu("&Analysis")
        for button, key in ((self.measure_btn, "M"), (self.clear_box_btn, "C"),
                            (self.target_btn, "T"), (self.doppler_btn, "D"), (self.waterfall_btn, "W")):
            command(analysis, button, key)
        analysis.addMenu(self.spectra)
        view.addAction("Resume live cursor and pan", self.resume_cursor).setShortcut("Escape")
        bar.addMenu("&Help").addAction("Image controls", lambda: QMessageBox.information(
            self, "Image controls", "Click for a row, Shift+click for a column. Alt/Option+click pins "
            "the cursor. Escape resumes tracking and panning.\n\nShift+drag measures a box. "
            "Spectrum transforms that box or the visible segment. T then drag inspects a focused "
            "point target. Use keys 1–6 for display modes."))

    def choose_tool(self, active):
        for button in (self.measure_btn, self.zoom_btn, self.target_btn):
            if button is not active:
                button.setChecked(False)

    def toggle_target(self, on):
        self.amp_view.getView().vb.target_mode = on
        self.clear_measurement()
        if on:
            self.measurement.setText("Drag around one isolated point within a focused segment.")

    def fit_image(self):
        if self.tiles:
            self.amp_view.getView().setRange(rect=self.image_bounds, padding=0)

    def panes(self):
        return self.comparison.panes if self.comparison else [self]

    def resume_cursor(self):
        for pane in self.panes():
            pane.choose_tool(None)
            pane.hide_cursor()
            pane.clear_measurement()

    def hide_cursor(self):
        self.pinned = False
        self.cursor_hit = None
        self.pixel.clear()
        for line in self.cursor_lines:
            line.hide()

    def hit(self, pos):
        if self.amp_view.getView().vb.sceneBoundingRect().contains(pos):
            for i in reversed(range(len(self.tiles))):
                seg, tile = self.tiles[i]
                if tile.isVisible():
                    p = tile.mapFromScene(pos)
                    if 0 <= p.x() < seg.cols and 0 <= p.y() < seg.rows:
                        return i, seg.row+int(p.y()), seg.col+int(p.x())

    def hover_pixel(self, pos, pin=False):
        if self.pinned and not pin:
            return
        hit = self.hit(pos)
        for pane in self.panes():
            if hit is None:
                pane.hide_cursor()
            else:
                pane.show_pixel(*hit, pin)
        if hit and self.comparison:
            self.comparison.pixel_readout(*hit)

    def show_pixel(self, index, row, col, pin):
        self.pinned = pin
        seg = self.tiles[index][0]
        z = self.swath_data[seg.swath][row, col]
        x = seg.slant.start + (col-seg.col)*seg.slant.step
        y = seg.azimuth.start + (row-seg.row)*seg.azimuth.step - self.image_origin
        for line, value in zip(self.cursor_lines, (y, x)):
            line.setValue(value)
            line.show()
        text = (f"{'Pinned • ' if pin else ''}{seg.swath}  Segment {seg.index}  •  Row {row}  Col {col}"
                f"  •  {x:.6f} km  •  {y:.6f} {seg.azimuth.unit}"
                f"  •  {20*math.log10(float(abs(z))+1e-12):.2f} dB  •  {np.angle(z):.3f} rad"
                f"  •  I {z.real:.5g}  Q {z.imag:.5g}")
        fit = seg.doppler
        if fit:
            delay = x*2000/299792458
            if fit.reference_time_s <= delay <= fit.end_time_s:
                dc = np.polynomial.polynomial.polyval(delay-fit.reference_time_s, fit.coefficients)
                text += f"  •  DC {dc:.2f} Hz"
        if self.comparison and self.comparison.matches and self is self.comparison.panes[1]:
            match = self.comparison.matches[index]
            ref = match.reference
            y, x = match.coordinates(row-ref.row, col-ref.col)
            text += (f"  •  Native B segment {match.source.number}  "
                     f"row {y+match.source.row:.2f}  col {x+match.source.col:.2f}")
        self.pixel.setText(text)
        self.cursor_hit = index, row, col

    def change_mode(self, mode, segments=None, progress=None):
        if not self.tiles and not segments:
            return
        plot = self.amp_view.getView()
        previews = []
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            source = [(seg, None) for seg in segments] if segments else self.tiles
            for i, (seg, old) in enumerate(source):
                data = self.swath_data[seg.swath]
                region = np.s_[seg.row:seg.row+seg.rows, seg.col:seg.col+seg.cols]
                if mode in COMPARISONS:
                    other = self.comparison.panes[1]
                    b = other.swath_data[other.tiles[i][0].swath]
                    values = comparison_array(data[region], b[region], mode,
                                              lambda row: progress(seg.row+row))
                else:
                    values = display_array(data[region], mode)
                previews.append(values[::max(1, seg.rows//512), ::max(1, seg.cols//512)].flatten())
                tile = SwathImage(values)
                tile.setRect(seg.rect().translated(0, -self.image_origin))
                if old is not None:
                    tile.setVisible(old.isVisible())
                    plot.removeItem(old)
                    self.tiles[i] = seg, tile
                else:
                    self.tiles.append((seg, tile))
                plot.addItem(tile)
            overview = np.concatenate(previews)[None, :]
            low, high = np.nanpercentile(overview, [2, 98])
            if mode == COMPARISONS[2]:
                low, high = 0, 1
            elif mode in (MODES[2], COMPARISONS[1]):
                low, high = -np.pi, np.pi
            elif mode in MODES[3:5] or (mode == COMPARISONS[0] and low < 0 < high):
                high = max(abs(low), abs(high), 1e-12)
                low = -high
            self.amp_view.setImage(overview, autoRange=False, autoLevels=False)
            self.amp_view.setLevels(low, high if high > low else low+1)
            if self.tiff_format.isEnabled() and mode != MODES[0]:
                self.previous_format = self.tiff_format.currentIndex()
                self.tiff_format.setCurrentIndex(1)
            elif not self.tiff_format.isEnabled() and mode == MODES[0]:
                self.tiff_format.setCurrentIndex(self.previous_format)
            self.tiff_format.setEnabled(mode == MODES[0])
            hist = self.amp_view.ui.histogram
            hist.axis.setLabel(mode)
            palette = {MODES[2]: "cyclic", COMPARISONS[0]: "bipolar",
                       COMPARISONS[1]: "cyclic", COMPARISONS[2]: "viridis"}
            hist.gradient.loadPreset(palette.get(mode, "grey"))
            self.sync_tiles()
            for _, tile in self.tiles:
                tile.prepare_cache()
        finally:
            QApplication.restoreOverrideCursor()

    def region(self, rect, limit=None):
        # Pick the topmost segment under the center, respecting overlaps and gaps.
        for i in reversed(range(len(self.tiles))):
            seg, tile = self.tiles[i]
            bounds = seg.rect().translated(0, -self.image_origin)
            if not tile.isVisible() or not bounds.contains(rect.center()):
                continue
            slices = []
            for a, b, start, axis, offset, n in (
                (rect.top(), rect.bottom(), bounds.top(), seg.azimuth, seg.row, seg.rows),
                (rect.left(), rect.right(), bounds.left(), seg.slant, seg.col, seg.cols)):
                lo = max(0, math.ceil((a-start)/axis.step-.5))
                hi = min(n, math.floor((b-start)/axis.step-.5)+1)
                if hi <= lo:
                    raise ValueError("Select a larger area.")
                if limit and hi-lo > limit:
                    lo += (hi-lo-limit)//2
                    hi = lo+limit
                slices.append(slice(offset+lo, offset+hi))
            return i, tuple(slices)
        raise ValueError("Center the box inside a visible segment.")

    def show_spectrum(self, axes):
        if not self.tiles:
            return
        vb = self.amp_view.getView().vb
        try:
            i, region = self.region(vb.box.rect() if vb.box.isVisible() else vb.viewRect(), 2048)
            seg = self.tiles[i][0]
            image = spectrum(self.swath_data[seg.swath][region], axes)
        except ValueError as exc:
            QMessageBox.warning(self, "Spectrum", str(exc))
            return
        rows, cols = image.shape
        y, x = region
        horizontal = Axis("Range frequency", "MHz", -(cols//2)/(cols*seg.fast.step),
                          1/(cols*seg.fast.step)) if 1 in axes else replace(
                              seg.slant, start=seg.slant.start+(x.start-seg.col)*seg.slant.step)
        name, unit = ("Azimuth frequency", "Hz") if seg.azimuth.unit == "s" else ("Delay", "s")
        vertical = Axis(name, unit, -(rows//2)/(rows*seg.azimuth.step),
                        1/(rows*seg.azimuth.step)) if 0 in axes else replace(
                            seg.azimuth, start=seg.azimuth.start+(y.start-seg.row)*seg.azimuth.step)
        win = QMainWindow(self)
        win.setAttribute(Qt.WA_DeleteOnClose)
        win.setWindowTitle(f"{seg.swath} segment {seg.index} • rows {y.start}–{y.stop-1} "
                           f"• cols {x.start}–{x.stop-1} • Hann spectrum")
        plot = pg.PlotItem(viewBox=MeasurementViewBox())
        view = pg.ImageView(view=plot)
        low, high = np.percentile(image, [3, 99.9])
        view.setImage(image.T, autoRange=False, levels=(low, max(low+1e-6, high)))
        view.ui.roiBtn.hide()
        view.ui.menuBtn.hide()
        rect = image_rect(horizontal, vertical, cols, rows)
        view.getImageItem().setRect(rect)
        plot.vb.setAspectLocked(False)
        plot.vb.invertY(False)
        plot.setRange(rect=rect, padding=0)
        horizontal.label(plot, "bottom")
        vertical.label(plot, "left")
        view.ui.histogram.axis.setLabel("Magnitude (dB)")
        view.ui.histogram.gradient.loadPreset("inferno")
        plot.vb.measured.connect(lambda r: win.statusBar().showMessage(
            measurement_text("Spectrum", horizontal.unit, vertical.unit, r)))
        win.statusBar().showMessage("Shift-drag to measure")
        win.setCentralWidget(view)
        win.resize(950, 680)
        self.show_analysis_window(win)

    def inspect_target(self, rect):
        try:
            index, region = self.region(rect)
            responses = []
            segments = [pane.tiles[index][0] for pane in self.panes()]
            for i, (pane, seg) in enumerate(zip(self.panes(), segments)):
                if i == 1 and self.comparison.matches:
                    match = self.comparison.matches[index]
                    source = match.source
                    box = match.native_box(region)
                    y, x = (max(0, r.start-41) for r in box)
                    patch = source.samples(np.s_[y:box[0].stop+41, x:box[1].stop+41])
                    local = replace(seg, row=0, col=0, rows=patch.shape[0], cols=patch.shape[1],
                                    azimuth=replace(seg.azimuth, step=source.spacing[0]),
                                    slant=replace(seg.slant, step=source.spacing[1]/1000),
                                    azimuth_spacing_m=source.metres)
                    segments[i] = local
                    shifted = tuple(slice(r.start-n, r.stop-n) for r, n in zip(box, (y, x)))
                    row, col, *cuts = point_response(patch, local, shifted)
                    responses.append((row+y+source.row, col+x+source.col, *cuts))
                else:
                    responses.append(point_response(pane.swath_data[seg.swath], seg, region))
        except ValueError as exc:
            QMessageBox.warning(self, "Point target", str(exc))
            return
        win = target_window(self, segments, responses)
        self.show_analysis_window(win)

    def clear_data(self):
        if self.jobs:
            return
        for win in list(getattr(self, "_analysis_windows", [])):
            win.close()
        plot = self.amp_view.getView()
        self.resume_cursor()
        self.spectrum_btn.setEnabled(False)
        self.target_btn.setEnabled(False)
        plot.vb.measurement_enabled = False
        plot.vb.anchor = None
        for _, tile in self.tiles:
            plot.removeItem(tile)
            tile.clear()
            tile.previews.clear()
        self.tiles.clear()
        self.bursts.setEnabled(False)
        self.draw_bursts()
        self.swath_data.clear()
        self.swath_bounds.clear()
        self.amp_view.clear()
        self.amp_view.ui.histogram.plot.clear()
        self.image_origin = 0
        self.current_row = None
        self.current_swath = None
        self.segment_picker.blockSignals(True)
        self.segment_picker.clear()
        self.segment_picker.blockSignals(False)
        self.segment_picker.hide()
        plot.hideAxis("top")
        for side in ("left", "bottom"):
            plot.setLabel(side, "")
        plot.setRange(xRange=(0, 1), yRange=(0, 1), padding=0)
        self.doppler_btn.setEnabled(False)
        self.save_btn.setEnabled(False)
        self.geocode_btn.setEnabled(False)
        self.waterfall_btn.setEnabled(False)
        self.status_label.setText("No file loaded")
        self.setWindowTitle("CF32 Amplitude Viewer")
        self.statusBar().clearMessage()

    def geocode_image(self):
        if self.jobs or not self.geocode_btn.isEnabled():
            return
        from PySide6.QtCore import QStandardPaths
        from viewer_focused import focused_map
        from viewer_insar_panel import background
        from viewer_map_panel import GeographicPanel

        segments = [s for s,tile in self.tiles if tile.isVisible()]
        if not segments:
            return
        origin = min(s.origin_ticks for s,_ in self.tiles)
        arrays = self.swath_data.copy()
        paths = {s.swath:Path(arrays[s.swath].filename) for s in segments}
        cache = Path(QStandardPaths.writableLocation(QStandardPaths.GenericCacheLocation))/'sentinel1_decode'
        spacing = self.settings.map_spacing.value()
        output = None
        if spacing <= 30 or self.settings.terrain_export.isChecked():
            source = next(iter(paths.values()))
            name, _ = QFileDialog.getSaveFileName(
                self, "Export geocoded power and local RTC",
                str(source.with_name(f"{source.stem}_rtc_{spacing}m.tif")), "GeoTIFF (*.tif)")
            if not name:
                return
            output = Path(name)
            if output.suffix.lower() not in (".tif",".tiff"):
                QMessageBox.warning(self,"Terrain export","Select a .tif or .tiff destination.")
                return
        bar = QProgressDialog("Preparing focused map…","Cancel",0,0,self)
        bar.setWindowModality(Qt.WindowModal)
        bar.show()
        try:
            result = background(bar,lambda report: focused_map(
                paths,origin,segments,arrays,spacing,cache,report,output))
            if output is not None:
                self.statusBar().showMessage(f"Saved geocoded power and RTC to {output}",15000)
                return
            geo,z,intensity,metadata = result
            layers = {MODES[0]:display_array(z,MODES[0]),MODES[2]:display_array(z,MODES[2]),
                      'Multilook intensity (dB)':intensity}
            panel = GeographicPanel(self,geo,layers,metadata,focused=z)
            self.show_analysis_window(panel)
        except InterruptedError:
            pass
        except Exception as exc:
            QMessageBox.warning(self,"Focused geocoding failed",str(exc))
        finally:
            bar.close()

    def save_tiff(self):
        visible = dict.fromkeys(seg.swath for seg, tile in self.tiles if tile.isVisible())
        if not visible:
            return
        sources = [self.swath_data[swath] for swath in visible]
        default = Path(sources[0].filename).with_suffix(".tif")
        if len(sources) == 1:
            filename, _ = QFileDialog.getSaveFileName(
                self, "Save full swath as TIFF", str(default), "TIFF (*.tif *.tiff)",
                options=QFileDialog.Option.DontConfirmOverwrite)
            if not filename:
                return
            paths = [Path(filename if filename.lower().endswith((".tif", ".tiff")) else filename + ".tif")]
        else:
            folder = QFileDialog.getExistingDirectory(self, "Save one TIFF per swath", str(default.parent))
            if not folder:
                return
            paths = [Path(folder) / Path(data.filename).with_suffix(".tif").name for data in sources]

        existing = [str(path) for path in paths if path.exists()]
        if existing and QMessageBox.question(self, "Overwrite TIFF files?",
                "Replace the following files?\n" + "\n".join(existing),
                QMessageBox.Yes | QMessageBox.No, QMessageBox.No) != QMessageBox.Yes:
            return

        levels = self.amp_view.ui.histogram.getLevels() if self.tiff_format.currentIndex() == 0 else None
        total = sum(len(data) for data in sources)
        progress = QProgressDialog("Preparing TIFF…", "Cancel", 0, total, self)
        progress.setWindowModality(Qt.ApplicationModal)
        progress.setAutoClose(False)
        progress.setAutoReset(False)
        completed = 0

        def update(row):
            progress.setValue(completed + row)
            if progress.wasCanceled():
                raise InterruptedError

        try:
            for path, data in zip(paths, sources):
                progress.setLabelText(f"Saving {path.name}…")
                write_swath_tiff(path, data, levels, update)
                completed += len(data)
            self.statusBar().showMessage(f"Saved {len(paths)} TIFF file(s) in {paths[0].parent}", 8000)
        except InterruptedError:
            self.statusBar().showMessage("Export canceled. Completed TIFFs were kept.", 6000)
        except ImportError:
            QMessageBox.critical(self, "TIFF export", "Install tifffile in the viewer environment to export TIFFs.")
        except Exception as exc:
            QMessageBox.critical(self, "TIFF export failed", f"{path}\n{exc}")
        finally:
            progress.close()
            progress.deleteLater()

    def clear_measurement(self):
        self.amp_view.getView().vb.box.hide()
        self.measurement.clear()

    def show_measurement(self, rect):
        self.measurement.setText(measurement_text("Image", *self.amp_view.measurement_units, rect))

    def process_dat(self, level):
        source, _ = QFileDialog.getOpenFileName(self, "Open Sentinel-1 data", "", "Data files (*.dat)")
        if not source:
            return
        swath, ok = QInputDialog.getItem(self, "Select swath", "Swath", SWATHS, 0, False)
        if not ok:
            return
        path = Path(source)
        if swath == "All Swaths":
            folder = QFileDialog.getExistingDirectory(
                self, "Create or choose a folder for IW1, IW2 and IW3", str(path.parent)
            )
            if not folder:
                return
            jobs = [SwathJob(iw, Path(folder) / f"{path.stem}_{iw}_{level}.cf32") for iw in IW_SWATHS]
        else:
            default = path.with_name(f"{path.stem}_{swath}_{level}.cf32")
            filename, _ = QFileDialog.getSaveFileName(
                self, "Save CF32 (dimensions added automatically)", str(default), "CF32 files (*.cf32)",
                options=QFileDialog.Option.DontConfirmOverwrite,
            )
            if not filename:
                return
            jobs = [SwathJob(swath, Path(filename if filename.lower().endswith(".cf32") else filename + ".cf32"))]

        # Resolve every overwrite choice before starting any of the jobs.
        try:
            for job in jobs:
                if not self.prepare_output(job):
                    return
                if job.saved and len(jobs) > 1:
                    read_grid(job.saved, job.swath, level, path.name)
        except (OSError, ValueError) as exc:
            QMessageBox.critical(self, "Cannot use output", str(exc))
            return
        if any(job.saved is None for job in jobs) and not WRITER.is_file():
            QMessageBox.critical(self, "Missing processor", f"Build s1_write first. Expected {WRITER}")
            return

        self.clear_btn.setEnabled(False)
        self.settings.setEnabled(False)
        self.jobs = jobs
        self.source = source
        self.level = level
        self.run_next_swath()

    def prepare_output(self, job):
        output = job.output
        # s1_write appends dimensions. Avoid adding them twice when the user
        # selects a previously generated file in the save dialog.
        selected = output if output.is_file() else None
        if selected:
            stem = re.sub(r"_\d+_\d+$", "", output.stem)
            output = output.with_name(stem + output.suffix)
        pattern = re.compile(re.escape(output.stem) + r"_\d+_\d+\.(?:cf32|json)", re.IGNORECASE)
        matches = sorted(p for p in output.parent.iterdir() if pattern.fullmatch(p.name) and p.is_file())
        job.output = output
        if not selected and not matches:
            return True
        files = [selected] if selected else [p for p in matches if p.suffix.lower() == ".cf32"]
        dialog = QMessageBox(self)
        dialog.setWindowTitle("Existing output")
        dialog.setIcon(QMessageBox.Question)
        if len(files) == 1:
            dialog.setText(f"{files[0].name} already exists.")
        elif files:
            dialog.setText(f"{len(files)} CF32 files match {output.stem}.")
        else:
            dialog.setText(f"Metadata already exists for {output.stem}.")
        dialog.setInformativeText(
            "Overwrite runs processing again and replaces the CF32 and JSON files "
            "if the output dimensions match. Different dimensions produce new files."
        )
        existing = dialog.addButton("Open Existing", QMessageBox.AcceptRole) if files else None
        overwrite = dialog.addButton("Overwrite", QMessageBox.DestructiveRole)
        cancel = dialog.addButton(QMessageBox.Cancel)
        dialog.setDefaultButton(existing or cancel)
        dialog.exec()
        if existing and dialog.clickedButton() == existing:
            path = files[0]
            if len(files) > 1:
                name, ok = QInputDialog.getItem(
                    self, "Open Existing", "CF32 file", [p.name for p in files], 0, False
                )
                if not ok:
                    return False
                path = output.parent / name
            job.saved = path
            return True
        return dialog.clickedButton() == overwrite

    def run_next_swath(self):
        for i, job in enumerate(self.jobs, 1):
            if job.saved is not None:
                continue
            self.active_job = job
            self.writer_output = b""
            for button in self.process_actions:
                button.setEnabled(False)
            self.processing_prefix = f"Swath {i}/{len(self.jobs)} • {job.swath} • {self.level.replace('_', ' ')}"
            self.pending_output = b""
            self.processing_bar.setRange(0, 0)
            self.processing_bar.setFormat("Reading packets")
            self.processing_bar.show()
            self.statusBar().showMessage(f"{self.processing_prefix} • Reading {Path(self.source).name}")
            self.writer.start(str(WRITER), [
                "save_swath_as_cf32", job.swath, self.level, self.source, str(job.output),
                *self.settings.arguments(self.level, job.swath),
            ])
            return

        jobs = self.jobs
        self.set_processing_idle()
        if len(jobs) == 1:
            loaded = self.load_file(jobs[0].saved)
        else:
            loaded = self.load_swaths(jobs, self.level, Path(self.source).name)
        if loaded and self.settings.auto_geocode.isChecked() and self.level=="azimuth_compressed":
            self.geocode_image()

    def read_writer_output(self):
        # Keep the final save message and recent diagnostics even on verbose runs.
        chunk = bytes(self.writer.readAllStandardOutput())
        self.writer_output = (self.writer_output + chunk)[-65536:]
        lines = (self.pending_output + chunk).split(b"\n")
        self.pending_output = lines.pop()[-1024:]
        for line in lines:
            match = re.fullmatch(rb"Processing (burst|block) (\d+) of (\d+)", line.strip())
            if match:
                _, index, total = match.groups()
                self.processing_bar.setFormat("%v / %m complete")
                self.processing_bar.setRange(0, int(total))
                self.processing_bar.setValue(int(index)-1)
                self.statusBar().showMessage(f"{self.processing_prefix} • {line.decode().strip()}")
            elif written := re.fullmatch(rb"Writing CF32 (\d+) of (\d+)", line.strip()):
                count, total = map(int, written.groups())
                self.processing_bar.setFormat("%p% written")
                self.processing_bar.setRange(0, total)
                self.processing_bar.setValue(count)
                self.statusBar().showMessage(f"{self.processing_prefix} • Writing CF32 • {count:,}/{total:,} rows")
            elif line.startswith(b"Metadata saved to "):
                self.statusBar().showMessage(f"{self.processing_prefix} • Finishing output")
                self.processing_bar.setValue(self.processing_bar.maximum())

    def writer_error(self, error):
        if error == QProcess.FailedToStart:
            self.processing_failed(self.writer.errorString())

    def processing_failed(self, message):
        if len(self.jobs) > 1:
            message = f"{self.active_job.swath} failed. Any completed swaths remain in {self.active_job.output.parent}.\n\n{message}"
        self.set_processing_idle()
        QMessageBox.critical(self, "Processing failed", message)

    def set_processing_idle(self):
        self.processing_bar.hide()
        self.jobs = []
        self.clear_btn.setEnabled(True)
        self.settings.setEnabled(True)
        self.statusBar().clearMessage()
        for button in self.process_actions:
            button.setEnabled(True)

    def processing_finished(self, code, status):
        self.read_writer_output()
        log = self.writer_output.decode(errors="replace").strip()
        # Require the final output path even if the process exited normally.
        saved = re.search(r"^Data successfully saved to (.+)\.$", log.replace("\r\n", "\n"), re.MULTILINE)
        if status != QProcess.NormalExit or code != 0 or not saved:
            self.processing_failed(log[-1500:] or f"s1_write stopped without saving (exit code {code}).")
            return
        path = Path(saved.group(1))
        self.active_job.saved = path
        if len(self.jobs) > 1:
            try:
                read_grid(path, self.active_job.swath, self.level, Path(self.source).name)
            except (OSError, ValueError) as exc:
                self.processing_failed(str(exc))
                return
        self.run_next_swath()

    def closeEvent(self, event):
        if self.writer.state() != QProcess.NotRunning:
            QMessageBox.information(self, "Processing", "Wait for processing to finish before closing.")
            event.ignore()
            return
        super().closeEvent(event)

    def open_file(self):
        filename, _ = QFileDialog.getOpenFileName(
            self,
            "Open CF32 file",
            "",
            "CF32 files (*.cf32);;All files (*)",
        )
        if filename:
            self.load_file(filename)

    def compare_files(self):
        paths = []
        for side in ("reference", "comparison"):
            filename, _ = QFileDialog.getOpenFileName(
                self, f"Compare — {side} image", str(paths[0].parent) if paths else "",
                "CF32 or Sentinel-1 SLC (*.cf32 *.tif *.tiff)")
            if not filename:
                return
            paths.append(Path(filename))
        if paths[0].suffix.lower() != ".cf32":
            paths.reverse()
        try:
            if paths[0].suffix.lower() != ".cf32":
                raise ValueError("Select at least one CF32 image as the reference.")
            a = read_grid(paths[0])
            b = read_grid(paths[1]) if paths[1].suffix.lower() == ".cf32" else None
            if b and (not self.auto_register.isChecked() or
                      a[0] != "azimuth_compressed" or b[0] != a[0]):
                validate_comparison(a, b)
                window = ComparisonWindow(self, paths, [a, b])
            else:
                window = self.register_comparison(paths, a, b)
            self.show_analysis_window(window)
        except InterruptedError:
            self.statusBar().showMessage("Registration canceled", 4000)
        except ImportError as exc:
            QMessageBox.critical(self, "Registration", f"Install scipy and tifffile for registration.\n{exc}")
        except (OSError, ValueError, MemoryError) as exc:
            QMessageBox.critical(self, "Cannot compare images", str(exc))

    def register_comparison(self, paths, a, b):
        from viewer_registration import register, already_aligned
        if b:
            try:
                validate_comparison(a, b)
            except ValueError:
                pass
            else:
                if already_aligned(paths, a, b):
                    return ComparisonWindow(self, paths, [a, b])
        progress = QProgressDialog("Reading grids…", "Cancel", 0, 1000, self)
        progress.setWindowTitle("Automatic registration")
        progress.setWindowModality(Qt.ApplicationModal)
        progress.setAutoClose(False)
        progress.setAutoReset(False)
        progress.show()

        def update(fraction, message):
            progress.setLabelText(message)
            progress.setValue(round(fraction*1000))
            if progress.wasCanceled():
                raise InterruptedError
        try:
            update(0, "Reading grids…")
            aligned, common, matches, rejected = register(paths[0], a, paths[1], b, update)
            grid = a[0], a[1], common
            other = a[0], a[1], [replace(s, doppler=None) for s in common]
            window = ComparisonWindow(self, paths, [grid, other], aligned, matches)
            method = ""
            if matches[0].orbit_assisted:
                edges = sum(m.esd_report.startswith("ESD to") for m in matches)
                method = f"Orbit + ESD ({edges} overlaps) • " if edges else "Orbit • no usable ESD overlaps • "
            window.registration.setText(method+f"Registered {len(common)}/{len(a[2])} segments • "
                                        f"median fit residual {np.median([m.residual for m in matches]):.2f} px")
            lines = [f"A {m.reference.index} → B {m.source.number}   •   {m.count} matches   •   "
                     f"{m.residual:.3f} px median residual • correlation {m.correlation:.2f} "
                     f"{m.esd_report}" for m in matches]
            window.registration.setToolTip("\n".join(lines+rejected))
            return window
        finally:
            progress.close()
            progress.deleteLater()

    def load_file(self, filename):
        try:
            path = Path(filename)
            level, shape, segments = read_grid(path)
            self.display_grids([(path, shape, segments)], level, path.name)
            return True
        except Exception as e:
            QMessageBox.critical(self, "Error loading file", str(e))

    def load_swaths(self, jobs, level, source):
        try:
            grids = []
            for job in jobs:
                _, shape, segments = read_grid(job.saved, job.swath, level, source)
                grids.append((job.saved, shape, segments))
            self.display_grids(grids, level, f"{source} • IW1 + IW2 + IW3")
            return True
        except Exception as e:
            QMessageBox.critical(self, "Error loading swaths", str(e))

    def display_grids(self, grids, level, title, aligned=None):
        # Preserve the relative timing of interleaved bursts across swaths.
        origin = min(group[0].origin_ticks for _, _, group in grids)
        segments = []
        arrays = {}
        for path, shape, group in grids:
            data = aligned if aligned is not None else np.memmap(path, dtype=np.complex64, mode="r", shape=shape)
            arrays[group[0].swath] = data
            for seg in group:
                start = seg.azimuth.start + (seg.origin_ticks - origin) / 65536
                segments.append(replace(seg, azimuth=replace(seg.azimuth, start=start)))
        for win in self.waterfalls[:]:
            win.close()
        self.hide_cursor()
        self.target_btn.setChecked(False)
        self.target_btn.setEnabled(level == "azimuth_compressed")
        self.geocode_btn.setEnabled(self.comparison is None and level == "azimuth_compressed")
        self.spectrum_btn.setEnabled(True)
        self.bursts.setEnabled(True)
        plot = self.amp_view.getView()
        for _, tile in self.tiles:
            plot.removeItem(tile)
        self.tiles.clear()
        self.swath_data = arrays
        self.save_btn.setEnabled(True)
        self.waterfall_btn.setEnabled(level != "range_doppler")
        # Focused samples can precede the first input pulse. Only the main
        # image uses elapsed output time, preserving packet timing in analysis.
        self.image_origin = min(seg.azimuth.start for seg in segments) if level != "range_doppler" else 0
        self.change_mode(self.mode.currentText(), segments)
        self.amp_view.measurement_units = (segments[0].slant.unit, segments[0].azimuth.unit)
        plot.vb.measurement_enabled = True
        segments[0].slant.label(plot, "bottom")
        vertical = segments[0].azimuth
        if level != "range_doppler":
            vertical = replace(vertical, name="Elapsed azimuth time")
        vertical.label(plot, "left")
        picker = self.segment_picker
        picker.blockSignals(True)
        picker.clear()
        # Doppler bins repeat for every segment and would overlap.
        if level != "range_doppler":
            picker.addItem("All Swaths" if len(grids) > 1 else "All segments", -1)
        if len(grids) > 1:
            for swath in arrays:
                picker.addItem(swath, swath)
        for i, seg in enumerate(segments):
            prefix = f"{seg.swath} • " if len(grids) > 1 else ""
            picker.addItem(f"{prefix}Segment {seg.index}", i)
        picker.setVisible(len(segments) > 1)
        picker.blockSignals(False)
        self.select_segment()
        self.setWindowTitle(f"CF32 Viewer – {title} ({level})")

    def sync_tiles(self):
        hist = self.amp_view.ui.histogram
        lut = None if hist.gradient.isLookupTrivial() else hist.getLookupTable(n=256)
        for _, tile in self.tiles:
            tile.set_colors(hist.getLevels(), lut)

    def update_swath_labels(self):
        plot = self.amp_view.getView()
        left, right = plot.vb.viewRange()[0]
        ticks = []
        for name, bounds in self.swath_bounds.items():
            # Center the name over the part still visible after zooming or panning.
            lo, hi = max(left, bounds.left()), min(right, bounds.right())
            if hi > lo:
                ticks.append(((lo + hi) / 2, name))
        # A close zoom into an overlap can put two names at the same pixel.
        gap = 64 * (right - left) / max(plot.vb.width(), 1)
        labels = []
        for center, name in sorted(ticks):
            if labels and center - labels[-1][0] < gap:
                previous, names = labels.pop()
                labels.append(((previous + center) / 2, f"{names} / {name}"))
            else:
                labels.append((center, name))
        plot.getAxis("top").setTicks([labels])

    def select_segment(self):
        self.clear_measurement()
        selected = self.segment_picker.currentData()
        self.swath_bounds.clear()
        bounds = QRectF()
        for i, (seg, tile) in enumerate(self.tiles):
            visible = selected in (-1, i, seg.swath)
            tile.setVisible(visible)
            if visible:
                rect = seg.rect().translated(0, -self.image_origin)
                bounds = bounds.united(rect)
                if seg.swath:
                    previous = self.swath_bounds.get(seg.swath, QRectF())
                    self.swath_bounds[seg.swath] = previous.united(rect)
        plot = self.amp_view.getView()
        available = any(seg.doppler is not None and tile.isVisible() for seg, tile in self.tiles)
        self.doppler_btn.setEnabled(available)
        self.doppler_btn.setToolTip(
            "Plot Doppler centroid versus slant range for the selected bursts" if available
            else "No Doppler fit in this selection. Reprocess IW data with Azimuth Compress."
        )
        plot.showAxis("top", bool(self.swath_bounds))
        self.draw_bursts()
        self.image_bounds = bounds
        self.hide_cursor()
        self.fit_image()
        self.update_swath_labels()
        self.current_row = None
        self.current_swath = None
        registered = self.comparison and self.comparison.matches and self.comparison.panes and self is not self.comparison.panes[0]
        self.status_label.setText("B resampled onto A • Point targets measured on native pixels" if registered
                                  else "Click for a row • Shift+click for a column • Option/Alt+click to pin")

    def on_amplitude_clicked(self, event):
        if event.button() != Qt.LeftButton or not self.tiles:
            return
        if event.modifiers() & Qt.AltModifier:
            if self.pinned:
                for pane in self.panes():
                    pane.hide_cursor()
            else:
                self.hover_pixel(event.scenePos(), pin=True)
            return
        hit = self.hit(event.scenePos())
        if hit and not self.target_btn.isChecked():
            i, row, col = hit
            self.analyze(self.tiles[i][0], row, col, bool(event.modifiers() & Qt.ShiftModifier))

    def analyze(self, seg, row, col, column):
        if self.comparison is not None:
            index = next(i for i, (item, _) in enumerate(self.tiles) if item is seg)
            self.comparison.analyze(index, row, col, column)
            return
        self.open_signal_analysis_window([self.signal_analysis(seg, row, col, column)])

    def signal_analysis(self, seg, row, col, column):
        data = self.swath_data[seg.swath]
        self.current_swath = seg.swath
        if column:
            signal = data[seg.row:seg.row + seg.rows, col]
            x = seg.azimuth
            title = f"Column {col} • Segment {seg.index}"
            # The Fourier dual of a Doppler-frequency grid is time.
            name, unit = ("Doppler frequency", "Hz") if x.unit == "s" else ("Delay", "s")
            self.current_row = None
        else:
            signal = data[row, seg.col:seg.col + seg.cols]
            x = seg.fast
            title = f"Row {row} • Segment {seg.index}"
            name, unit = "Range frequency", "MHz"
            self.current_row = row

        if len(self.swath_data) > 1:
            title = f"{seg.swath} • {title}"
        window = min(64, len(signal))
        nfft = 256
        spec = compute_spectrogram(signal, nperseg=window, noverlap=window - 1, nfft=nfft)
        # One-sample hop, with the first frame centered on the first window.
        frames = Axis(x.name, x.unit, x.start + (window - 1) * x.step / 2, x.step)
        y = Axis(name, unit, -0.5 / x.step, 1 / (nfft * x.step))
        rect = image_rect(frames, y, spec.shape[1], spec.shape[0])
        self.status_label.setText(f"{title} • {window}-sample window • {nfft} FFT bins")
        return signal.copy(), x, title, spec, y, rect

    def analysis_window(self, title):
        win = QMainWindow(self)
        win.setAttribute(Qt.WA_DeleteOnClose)
        win.setWindowTitle(title)
        win.resize(1150, 900)

        central = QWidget()
        win.setCentralWidget(central)
        layout = QVBoxLayout(central)

        controls = QHBoxLayout()
        measure = QPushButton("Measure")
        measure.setCheckable(True)
        clear = QPushButton("Clear")
        zoom = QPushButton("Zoom Box")
        zoom.setCheckable(True)
        reset = QPushButton("Reset Zoom")
        measure.toggled.connect(lambda on: zoom.setChecked(False) if on else None)
        zoom.toggled.connect(lambda on: measure.setChecked(False) if on else None)
        controls.addWidget(measure)
        controls.addWidget(clear)
        controls.addWidget(zoom)
        controls.addWidget(reset)
        controls.addWidget(QLabel("Drag to use the selected tool • Shift-drag to measure"))
        controls.addStretch()
        layout.addLayout(controls)
        readout = QLabel("Draw a box to see the horizontal range and vertical span.")
        readout.setTextInteractionFlags(Qt.TextSelectableByMouse)
        layout.addWidget(readout)

        return win, layout, measure, clear, zoom, reset, readout

    def show_waterfall(self):
        groups = []
        for seg, tile in self.tiles:
            if not tile.isVisible():
                continue
            if (not groups or seg.swath != groups[-1][-1].swath
                    or not math.isclose(seg.fast.step, groups[-1][-1].fast.step)
                    or seg.row != groups[-1][-1].row + groups[-1][-1].rows):
                groups.append([])
            groups[-1].append(seg)
        if not groups:
            return
        labels = [f"{g[0].swath} • Rows {g[0].row}–{g[-1].row + g[-1].rows - 1}" for g in groups]
        selection = next((i for i, g in enumerate(groups) if g[0].swath == self.current_swath), 0)
        if len(groups) > 1:
            label, ok = QInputDialog.getItem(self, "Waterfall", "Sample stream", labels, selection, False)
            if not ok:
                return
            selection = labels.index(label)
        group = groups[selection]
        swath = group[0].swath
        stream = WaterfallStream(self.swath_data[swath], group)
        row = stream.first
        if swath == self.current_swath and self.current_row is not None and row <= self.current_row < stream.stop:
            row = self.current_row
        win, layout, *controls = self.analysis_window(f"Waterfall — {labels[selection]} — {self.windowTitle()}")
        panel = WaterfallPanel(stream, row, controls)
        layout.addWidget(panel)
        plot = self.amp_view.getView()
        marker = pg.PlotCurveItem(pen=pg.mkPen("#ffc75b", width=2))
        marker.setZValue(80)
        plot.addItem(marker, ignoreBounds=True)
        def follow():
            self.follow_waterfall(stream, marker, panel.row.value())
        panel.row.valueChanged.connect(follow)
        self.segment_picker.currentIndexChanged.connect(follow)
        self.waterfalls.append(win)
        def detach():
            self.waterfalls.remove(win)
            self.segment_picker.currentIndexChanged.disconnect(follow)
            plot.removeItem(marker)
        win.destroyed.connect(detach)
        follow()
        self.show_analysis_window(win)

    def plot_doppler(self):
        bursts = [seg for seg, tile in self.tiles if tile.isVisible() and seg.doppler is not None]
        if not bursts:
            return
        win, layout, measure, clear, zoom, reset, readout = self.analysis_window(
            f"Doppler centroid — {self.windowTitle()}"
        )
        win.resize(1050, 600)
        picker = QComboBox()
        if len(bursts) > 1:
            picker.addItem(f"All {len(bursts)} bursts", -1)
        for i, seg in enumerate(bursts):
            picker.addItem(f"{seg.swath} • Burst {seg.index}", i)
        layout.itemAt(0).layout().insertWidget(0, picker)
        details = QLabel()
        details.setTextInteractionFlags(Qt.TextSelectableByMouse)
        layout.addWidget(details)
        box = MeasurementViewBox()
        plot = pg.PlotWidget(viewBox=box)
        layout.addWidget(plot)
        plot.setLabel("bottom", "Slant range (km)")
        plot.setLabel("left", "Doppler centroid (Hz)")
        plot.showGrid(x=True, y=True, alpha=0.3)
        measure.toggled.connect(box.set_measure_mode)
        zoom.toggled.connect(box.set_zoom_mode)
        reset.clicked.connect(lambda: box.autoRange())
        box.measured.connect(lambda rect: readout.setText(measurement_text("Doppler", "km", "Hz", rect)))

        def clear_box():
            box.box.hide()
            readout.clear()

        clear.clicked.connect(clear_box)
        curves = []
        for i, seg in enumerate(bursts):
            # A quadratic only needs a small number of points for a smooth overview.
            ranges, hz = seg.doppler.curve(min(seg.cols, 1024))
            color = pg.intColor(i, hues=max(6, len(bursts)), minValue=230)
            curve = plot.plot(ranges, hz, pen=pg.mkPen(color, width=2))
            curve.setCurveClickable(True, width=8)
            curve.sigClicked.connect(lambda *args, i=i: picker.setCurrentIndex(picker.findData(i)))
            curves.append(curve)

        points = pg.ScatterPlotItem(
            size=8, hoverable=True, pen=None,
            tip=lambda x, y, data: f"{x:.3f} km   {y:.2f} Hz\nCoherence {data[0]:.3f}"
                                   f"   Residual {data[1]:+.2f} Hz   Weight {data[2]:.3f}",
        )
        plot.addItem(points)
        details.setWordWrap(True)

        def select_curve():
            points.clear()
            clear_box()
            selected = picker.currentData()
            for i, curve in enumerate(curves):
                curve.setVisible(selected in (-1, i))
            if selected == -1:
                details.setText("Click a curve or choose a burst to see its coefficients.")
            else:
                fit = bursts[selected].doppler
                c0, c1, c2 = fit.coefficients
                details.setText(
                    f"Reference delay {fit.reference_time_s * 1e6:.9g} µs     "
                    f"c₀ {c0:.9g} Hz     c₁ {c1:.9g} Hz/s     c₂ {c2:.9g} Hz/s²"
                )
                if fit.estimates:
                    points.setData([dict(pos=(t * 299792458 / 2000, f), data=(coh, r, w),
                                         brush="#f99e51" if w < coh**2 * 0.999 or not w else "#66cfff")
                                    for t, f, coh, r, w in fit.estimates])
                    rms = math.sqrt(sum(e[3] ** 2 for e in fit.estimates) / len(fit.estimates))
                    details.setText(details.text() + f"\nResidual RMS {rms:.2f} Hz     "
                                    f"Steering correction {fit.steering_offset_hz:+.2f} Hz     "
                                    "Hover for details. Orange points have reduced or zero weight.")
            box.autoRange()

        picker.currentIndexChanged.connect(select_curve)
        select_curve()
        self.show_analysis_window(win)

    def open_signal_analysis_window(self, analyses, labels=None):
        win, layout, measure, clear, zoom, reset, readout = self.analysis_window(analyses[0][2])
        columns = QHBoxLayout()
        layout.addLayout(columns)
        plots = []
        if labels:
            win.resize(1600, 900)
        for i, (signal, x, title, spec, frequency, rect) in enumerate(analyses):
            panel = QVBoxLayout()
            columns.addLayout(panel, 1)
            if labels:
                panel.addWidget(file_label(labels[i], i))
            glw = pg.GraphicsLayoutWidget()
            panel.addWidget(glw)
            plots.append(self.draw_analysis(glw, measure, clear, zoom, reset, readout,
                                            signal, x, spec, frequency, rect))
        if labels:
            link_ranges(*plots, x_only=True, dx=analyses[1][1].start - analyses[0][1].start)
            overlay = QCheckBox("Overlay other file (dashed)")
            layout.itemAt(0).layout().addWidget(overlay)
            panels = win.findChildren(pg.GraphicsLayoutWidget)
            curves = []
            for i, panel in enumerate(panels):
                other = panels[1-i]
                for j in range(4):
                    for curve in other.getItem(j, 0).listDataItems()[:2 if j == 0 else 1]:
                        _, values = curve.getData()
                        pen = pg.mkPen("#ffbf54" if j or len(curves)%2 == 0 else "#6de3ff",
                                       style=Qt.DashLine)
                        item = panel.getItem(j, 0).plot(analyses[i][1].values(len(values)), values, pen=pen)
                        item.hide()
                        curves.append(item)
            overlay.toggled.connect(lambda on: [item.setVisible(on) for item in curves])
        self.show_analysis_window(win)

    @staticmethod
    def draw_analysis(glw, measure, clear, zoom, reset, readout, signal, x, spec, frequency, spec_rect):

        views = []

        def clear_measurement():
            for view in views:
                view.box.hide()
            readout.clear()

        def show_measurement(active, name, unit, rect):
            for view in views:
                if view is not active:
                    view.box.hide()
            readout.setText(measurement_text(name, x.unit, unit, rect))

        def reset_zoom():
            for view in views[:-1]:
                view.autoRange()
            spectrogram.setYRange(spec_rect.top(), spec_rect.bottom(), padding=0)

        reset.clicked.connect(reset_zoom)

        def add_plot(name, unit, axis_label=None):
            view = MeasurementViewBox()
            plot = glw.addPlot(title=name, row=len(views), col=0, viewBox=view)

            plot.getAxis("left").enableAutoSIPrefix(False)
            # Identical plot widths keep linked X ranges aligned during box zoom.
            plot.getAxis("left").setWidth(96)
            label = axis_label or ("Phase" if unit == "rad" else name)
            plot.setLabel("left", f"{label} ({unit})")
            views.append(view)
            measure.toggled.connect(view.set_measure_mode)
            zoom.toggled.connect(view.set_zoom_mode)
            view.measured.connect(lambda rect: show_measurement(view, name, unit, rect))
            return plot

        clear.clicked.connect(clear_measurement)
        t = x.values(len(signal))

        p1 = add_plot("Amplitude", "a.u.")
        p1.addLegend()
        p1.plot(t, signal.real, pen='b', name="Real")
        p1.plot(t, signal.imag, pen='r', name="Imag")
        p1.showGrid(x=True, y=True)

        power_db = 20 * np.log10(np.abs(signal) + 1e-12)
        p2 = add_plot("Power", "dB")
        p2.plot(t, power_db, pen='g')
        p2.showGrid(x=True, y=True)

        phase = np.angle(signal)
        p3 = add_plot("Wrapped Phase", "rad")
        p3.plot(t, phase, pen='r')
        p3.showGrid(x=True, y=True)

        unwrapped = np.unwrap(phase)
        p4 = add_plot("Unwrapped Phase", "rad")
        p4.plot(t, unwrapped, pen='m')
        p4.showGrid(x=True, y=True)

        spectrogram = add_plot("Spectrogram", frequency.unit, frequency.name)
        x.label(spectrogram, "bottom")
        image = pg.ImageItem(spec.T, axisOrder="col-major", autoDownsample=True)
        image.setRect(spec_rect)
        spectrogram.addItem(image)
        spectrogram.setYRange(spec_rect.top(), spec_rect.bottom(), padding=0)
        histogram = pg.HistogramLUTItem(image=image)
        histogram.gradient.loadPreset("magma")
        histogram.axis.setLabel("Magnitude (dB)")
        glw.addItem(histogram, row=4, col=1)
        glw.ci.layout.setRowStretchFactor(4, 2)

        for plot in (p2, p3, p4, spectrogram):
            plot.setXLink(p1)

        return p1.vb

    def show_analysis_window(self, win):
        win.show()
        if not hasattr(self, "_analysis_windows"):
            self._analysis_windows = []
        self._analysis_windows.append(win)
        win.destroyed.connect(lambda: self._analysis_windows.remove(win))


def target_window(parent, segments, responses):
    seg = segments[0]
    win = QMainWindow(parent)
    win.setAttribute(Qt.WA_DeleteOnClose)
    win.setWindowTitle(f"Point target • {seg.swath} segment {seg.index}")
    win.resize(1120, 850)
    body = QWidget()
    win.setCentralWidget(body)
    layout = QVBoxLayout(body)
    controls = QHBoxLayout()
    layout.addLayout(controls)
    controls.addWidget(QLabel("Azimuth spacing (m per line)"))
    spacings = []
    for i, segment in enumerate(segments):
        spacing = QDoubleSpinBox()
        spacing.setDecimals(6)
        spacing.setRange(0, 100000)
        spacing.setSpecialValueText("Use time")
        spacing.setValue(segment.azimuth_spacing_m or 0)
        spacing.setToolTip("Set to zero to report azimuth IRW in milliseconds.")
        if len(segments) > 1:
            controls.addWidget(QLabel(chr(65+i)))
        controls.addWidget(spacing)
        spacings.append(spacing)
    controls.addStretch()
    controls.addWidget(QLabel("32× interpolation  •  Half-power width  •  Sidelobes to ±10 IRW"))
    table = QLabel()
    table.setTextInteractionFlags(Qt.TextSelectableByMouse)
    layout.addWidget(table)

    def update_table():
        rows = ["<tr><th>Target</th><th>Direction</th><th>IRW</th><th>Samples</th>"
                "<th>PSLR</th><th>ISLR</th></tr>"]
        for i, (row, col, rg, az, _) in enumerate(responses):
            seg = segments[i]
            spacing = spacings[i]
            label = f"{chr(65+i)} • row {row:.3f}, col {col:.3f}"
            for name, cut, scale, unit in (
                ("Range", rg, seg.slant.step*1000, "m"),
                ("Azimuth", az, spacing.value() or seg.azimuth.step*1000,
                 "m" if spacing.value() else "ms")):
                rows.append(f"<tr><td>{label}</td><td>{name}</td><td>{cut.width*scale:.3f} {unit}</td>"
                            f"<td>{cut.width:.3f}</td><td>{cut.pslr:.2f} dB</td>"
                            f"<td>{cut.islr:.2f} dB</td></tr>")
        table.setText('<table cellspacing="4" width="100%">' + "".join(rows) + "</table>")

    for spacing in spacings:
        spacing.valueChanged.connect(update_table)
    update_table()
    canvas = pg.GraphicsLayoutWidget()
    layout.addWidget(canvas, 1)
    plots = []
    scales = [(s.slant.step*1000, s.azimuth.step*1000) for s in segments]
    for j, (name, unit) in enumerate((("Range", "m"), ("Azimuth", "ms"))):
        plot = canvas.addPlot(row=1, col=j)
        plot.setLabel("bottom", f"{name} offset ({unit})")
        plot.setLabel("left", "Relative power (dB)")
        plot.showGrid(x=True, y=True, alpha=.25)
        plot.addLine(y=-10*math.log10(2), pen=pg.mkPen("#999999", style=Qt.DotLine))
        plot.addLegend()
        plots.append(plot)
    warnings = []
    for i, (row, col, rg, az, image) in enumerate(responses):
        label = chr(65+i)
        color = ("#5ae2ef", "#ffae58")[i]
        panel = canvas.addPlot(row=0, col=i, colspan=2 if len(responses)==1 else 1,
                               title=f"{label} • Relative power (dB) • −3, −13, −20 dB contours")
        panel.setAspectLocked(True)
        panel.setLabel("bottom", "Range offset (samples)")
        panel.setLabel("left", "Azimuth offset (lines)")
        item = pg.ImageItem(image.T, axisOrder="col-major", levels=(-45, 0))
        item.setLookupTable(pg.colormap.get("inferno").getLookupTable())
        panel.addItem(item)
        item.setRect(QRectF(-6-1/32, -6-1/32, 12+1/16, 12+1/16))
        for level in (-3, -13, -20):
            contour = pg.IsocurveItem(image.T, level=level, pen=pg.mkPen("w", width=.7),
                                      axisOrder="col-major")
            contour.setParentItem(item)
        for plot, scale, cut in zip(plots, scales[i], (rg, az)):
            plot.plot(cut.offsets*scale, cut.db, pen=pg.mkPen(color, width=1.5), name=label)
            plot.plot(np.array(cut.crossings)*scale, [-10*math.log10(2)]*2,
                      pen=None, symbol="o", symbolBrush=color, symbolSize=7)
            for boundary in cut.bounds:
                plot.addLine(x=boundary*scale, pen=pg.mkPen(color, style=Qt.DashLine))
            if cut.estimated_bounds or cut.pslr > -6:
                warnings.append(label)
    for j, plot in enumerate(plots):
        span = max(response[j+2].width*scales[i][j] for i, response in enumerate(responses))*10
        plot.setRange(xRange=(-span, span), yRange=(-55, 2), padding=0)
    note = "Dots mark half power. Dashed lines bound the mainlobe. Each cut is centered on its own peak."
    if warnings:
        note += "  Check " + ", ".join(sorted(set(warnings))) + " for clutter or uncertain minima."
    layout.addWidget(QLabel(note))
    return win


def file_label(path, index):
    label = QLabel(f"{chr(65 + index)}  •  {path.parent.name}/{path.name}")
    label.setTextFormat(Qt.PlainText)
    label.setToolTip(str(path))
    label.setWordWrap(True)
    label.setAlignment(Qt.AlignCenter)
    return label


def validate_comparison(left, right):
    _, shape, segments = left
    _, other_shape, others = right
    if shape != other_shape or len(segments) != len(others):
        raise ValueError("Compare requires matching image dimensions and segment counts.")
    for a, b in zip(segments, others):
        if (a.row, a.rows, a.col, a.cols) != (b.row, b.rows, b.col, b.cols):
            raise ValueError("The two images have different segment boundaries or valid columns.")
        for x, y in ((a.slant, b.slant), (a.azimuth, b.azimuth), (a.fast, b.fast)):
            if x.unit != y.unit or not math.isclose(x.step, y.step, rel_tol=1e-7):
                raise ValueError(f"Compare requires matching {x.name.lower()} resolution.")
        # Absolute origins may differ, but one translation must align every segment.
        for axis in ("slant", "azimuth"):
            x, y = getattr(a, axis), getattr(b, axis)
            delta = getattr(others[0], axis).start - getattr(segments[0], axis).start
            if abs(y.start - x.start - delta) > x.step / 2:
                raise ValueError("The two images have different spacing between segments.")


def link_ranges(left, right, dx=0, dy=0, x_only=False):
    # Copy data ranges directly so different axis label widths do not change the zoom.
    updating = False

    def sync(source, ranges, *_):
        nonlocal updating
        if updating:
            return
        updating = True
        try:
            target, sign = (right, 1) if source is left else (left, -1)
            target.setRange(xRange=[x + sign * dx for x in ranges[0]],
                            yRange=None if x_only else [y + sign * dy for y in ranges[1]],
                            padding=0)
        finally:
            updating = False

    left.sigRangeChanged.connect(sync)
    right.sigRangeChanged.connect(sync)
    sync(left, left.viewRange())


class ComparisonWindow(QWidget):
    def __init__(self, parent, paths, grids, aligned=None, matches=None):
        super().__init__(parent, Qt.Window)
        self.setAttribute(Qt.WA_DeleteOnClose)
        self.setWindowTitle(f"Compare — {paths[0].name} | {paths[1].name}")
        self.resize(1600, 850)
        self.paths = paths
        self.matches = matches
        self.panes = []
        root = QVBoxLayout(self)
        top, tools, layout = QHBoxLayout(), QHBoxLayout(), QHBoxLayout()
        root.addLayout(top)
        root.addLayout(tools)
        root.addLayout(layout, 1)
        self.labels = []
        self.columns = []
        for path, (level, shape, segments) in zip(paths, grids):
            container = QWidget()
            self.columns.append(container)
            layout.addWidget(container, 1)
            column = QVBoxLayout(container)
            column.setContentsMargins(0, 0, 0, 0)
            self.labels.append(file_label(path, len(self.panes)))
            column.addWidget(self.labels[-1])
            pane = CF32Viewer(comparison=self)
            column.addWidget(pane)
            pane.display_grids([(path, shape, segments)], level, path.name,
                               aligned if self.panes else None)
            if matches and self.panes:
                pane.save_btn.setEnabled(False)
            self.panes.append(pane)

        left, right = self.panes
        for button in ("target_btn", "measure_btn", "zoom_btn"):
            x, y = getattr(left, button), getattr(right, button)
            x.toggled.connect(y.setChecked)
            y.toggled.connect(x.setChecked)
        for i in range(len(MODES)):
            self.addAction(MODES[i], str(i+1), lambda checked=False, n=i: left.mode.setCurrentIndex(n) if left.mode.isEnabled() else None)
        left.mode.currentIndexChanged.connect(right.mode.setCurrentIndex)
        right.mode.currentIndexChanged.connect(left.mode.setCurrentIndex)
        for pane in self.panes:
            pane.target_btn.setEnabled(all(p.target_btn.isEnabled() for p in self.panes))
        for key, button in (("M", left.measure_btn), ("Z", left.zoom_btn), ("T", left.target_btn),
                            ("F", left.reset_btn)):
            self.addAction(button.text(), key, button.click)
        self.addAction("Resume tracking", "Escape", left.resume_cursor)
        self.addAction("Clear boxes", "C", lambda: [p.clear_measurement() for p in self.panes])
        a, b = (pane.tiles[0][0] for pane in self.panes)
        link_ranges(left.amp_view.getView().vb, right.amp_view.getView().vb,
                    b.slant.start - a.slant.start,
                    (b.azimuth.start - right.image_origin) - (a.azimuth.start - left.image_origin))
        left.segment_picker.currentIndexChanged.connect(right.segment_picker.setCurrentIndex)
        right.segment_picker.currentIndexChanged.connect(left.segment_picker.setCurrentIndex)

        self.kind = QComboBox()
        self.kind.addItems(["Side by side", "Blink", "Swipe", *COMPARISONS])
        self.link = QCheckBox("Link contrast")
        self.gain_db = 0.
        if matches:
            # Processor and production amplitudes can differ by hundreds of dB.
            # Offset only the display limits. Leave measurements and difference maps untouched.
            medians = [np.median(pane.amp_view.image) for pane in self.panes]
            self.gain_db = float(medians[1]-medians[0])
            self.link.setToolTip(f"Align median brightness (B − A {self.gain_db:.1f} dB). Samples are unchanged.")
        else:
            self.link.setToolTip("Share levels and color map. Always linked in Blink and Swipe.")
        self.blink = QPushButton("Show B  [Space]")
        self.blink.setCheckable(True)
        self.blink_action = self.addAction("Blink", "Space", self.blink.toggle)
        self.blink.setFocusPolicy(Qt.NoFocus)
        self.blink.toggled.connect(self.update_split)
        self.note = QLabel()
        self.note.setWordWrap(True)
        self.divider = pg.InfiniteLine(angle=90, movable=True, pen=pg.mkPen("#ffcd55", width=2),
                                       hoverPen=pg.mkPen("w", width=4))
        self.divider.setZValue(110)
        left.amp_view.getView().addItem(self.divider, ignoreBounds=True)
        self.divider.sigPositionChanged.connect(self.update_split)
        left.amp_view.getView().vb.sigXRangeChanged.connect(self.keep_split_visible)
        self.syncing = False
        self.derived = False
        top.addWidget(QLabel("Compare"))
        top.addWidget(self.kind)
        if matches and matches[0].orbit_assisted:
            from viewer_insar_panel import InSARPanel
            insar = QPushButton("InSAR…")
            insar.clicked.connect(lambda: InSARPanel(self).show())
            top.addWidget(insar)
        top.addWidget(self.link)
        top.addWidget(self.blink)
        top.addWidget(self.note, 1)
        self.registration = QLabel()
        if matches:
            self.registration.setWordWrap(True)
            top.addWidget(self.registration)
        for i, pane in enumerate(self.panes):
            menu = QMenu(self)
            button = QPushButton(f"{chr(65+i)} tools")
            button.setMenu(menu)
            top.addWidget(button)
            for tool in (pane.doppler_btn, pane.waterfall_btn, pane.save_btn):
                action = menu.addAction(tool.text())
                action.triggered.connect(tool.click)
                menu.aboutToShow.connect(lambda a=action, t=tool: a.setEnabled(t.isEnabled()))
                tool.hide()
            menu.addMenu(pane.spectra)
            pane.spectrum_btn.hide()
            pane.tiff_format.hide()
            formats = menu.addMenu("TIFF format")
            for j in range(pane.tiff_format.count()):
                action = formats.addAction(pane.tiff_format.itemText(j))
                action.setCheckable(True)
                action.triggered.connect(lambda checked=False, p=pane, n=j: p.tiff_format.setCurrentIndex(n))
                formats.aboutToShow.connect(lambda a=action, p=pane, n=j:
                                             a.setChecked(p.tiff_format.currentIndex() == n))
            menu.aboutToShow.connect(lambda m=formats, p=pane: m.setEnabled(p.tiff_format.isEnabled()))
            for item in (pane.mode, pane.segment_picker, pane.bursts, pane.measure_btn,
                         pane.clear_box_btn, pane.zoom_btn, pane.reset_btn, pane.target_btn):
                if pane is left:
                    tools.addWidget(item)
                else:
                    item.hide()
            hist = pane.amp_view.ui.histogram
            hist.sigLevelsChanged.connect(lambda *_, n=i: self.copy_contrast(n))
            hist.sigLookupTableChanged.connect(lambda *_, n=i: self.copy_contrast(n, True))
        left.clear_box_btn.clicked.connect(right.clear_measurement)
        left.bursts.toggled.connect(right.bursts.setChecked)
        self.addAction("Bursts", "B", left.bursts.toggle)
        left.mode.currentIndexChanged.connect(self.update_split)
        self.link.toggled.connect(lambda: self.copy_contrast(0, True))
        self.kind.currentIndexChanged.connect(self.switch_view)
        self.switch_view()

    def copy_contrast(self, source, colors=False):
        if self.syncing or self.derived or not self.link.isChecked():
            return
        self.syncing = True
        try:
            src = self.panes[source].amp_view.ui.histogram
            dst = self.panes[1-source].amp_view.ui.histogram
            if colors:
                dst.gradient.restoreState(src.gradient.saveState())
            levels = np.array(src.getLevels(), dtype=float)
            mode = self.panes[source].mode.currentText()
            gain = self.gain_db if source == 0 else -self.gain_db
            if mode in (MODES[0], MODES[5]):
                levels += gain
            elif mode != MODES[2]:
                levels *= 10**(gain/20)
            dst.setLevels(*levels)
        finally:
            self.syncing = False

    def keep_split_visible(self, *_):
        if self.kind.currentIndex() == 2:
            lo, hi = self.panes[0].amp_view.getView().vb.viewRange()[0]
            self.divider.setBounds((lo, hi))
            if not lo < self.divider.value() < hi:
                self.divider.setValue((lo+hi)/2)

    def pixel_readout(self, index, row, col):
        left, right = self.panes
        mode = self.kind.currentIndex()
        if not mode:
            return
        seg, tile = left.tiles[index]
        if self.derived:
            value = tile.image[row-seg.row, col-seg.col]
            left.pixel.setText(f"{seg.swath}  Segment {seg.index}  •  Row {row}  Col {col}"
                               f"  •  {self.kind.currentText()}  {value:.5g}")
            return
        x = seg.slant.start + (col-seg.col)*seg.slant.step
        show_b = x >= self.divider.value() if mode == 2 else self.blink.isChecked()
        pane = right if show_b else left
        pane.show_pixel(index, row, col, left.pinned)
        left.pixel.setText(("B  •  " if show_b else "A  •  ") + pane.pixel.text())

    def update_split(self, *_):
        mode = self.kind.currentIndex()
        use_b = mode == 2 or (mode == 1 and self.blink.isChecked())
        self.blink.setText("Show A  [Space]" if use_b else "Show B  [Space]")
        if mode == 1:
            self.labels[0].setText(self.paths[int(use_b)].name)
            self.note.setText("Showing B" if use_b else "Showing A")
        for (_, tile), (_, other) in zip(self.panes[0].tiles, self.panes[1].tiles):
            tile.partner = other if use_b else None
            tile.split = self.divider if mode == 2 else None
            tile.update()
        hit = getattr(self.panes[0], "cursor_hit", None)
        if hit:
            if mode == 0:
                self.panes[0].show_pixel(*hit, self.panes[0].pinned)
            else:
                self.pixel_readout(*hit)

    def switch_view(self, *_):
        left, right = self.panes
        mode = self.kind.currentIndex()
        was_derived = self.derived
        if not was_derived and mode >= 3:
            hist = left.amp_view.ui.histogram
            self.saved_contrast = hist.getLevels(), hist.gradient.saveState()
        self.derived = mode >= 3
        self.columns[1].setVisible(mode == 0)
        self.labels[0].setText(f"A  •  {self.paths[0].name}" if mode == 0 else
                               f"A  {self.paths[0].name}     |     B  {self.paths[1].name}")
        self.link.setEnabled(mode == 0)
        if mode in (1, 2):
            self.link.setChecked(True)
        left.mode.setEnabled(not self.derived)
        self.blink.setVisible(mode == 1)
        self.blink_action.setEnabled(mode == 1)
        self.blink.setChecked(False)
        self.divider.setVisible(mode == 2)
        warning = "Registered on A • phase not calibrated" if self.matches else "Native grids • check alignment"
        self.note.setText(warning if self.derived else
                          "Drag the divider • A left, B right" if mode == 2 else "")
        if self.derived:
            total = max(seg.row+seg.rows for seg, _ in left.tiles)
            progress = QProgressDialog("Computing " + self.kind.currentText(), "Cancel",
                                       0, total, self)
            progress.setWindowModality(Qt.WindowModal)
            progress.setMinimumDuration(600)
            def advance(row):
                progress.setValue(row)
                if progress.wasCanceled():
                    raise InterruptedError
            try:
                left.change_mode(self.kind.currentText(), progress=advance)
            except InterruptedError:
                # Rebuild A even if cancellation came halfway through replacing its tiles.
                self.kind.setCurrentIndex(0)
                return
            finally:
                progress.close()
                progress.deleteLater()
        elif was_derived:
            left.change_mode(left.mode.currentText())
            hist = left.amp_view.ui.histogram
            levels, colors = self.saved_contrast
            hist.gradient.restoreState(colors)
            hist.setLevels(*levels)
        if mode == 2:
            self.keep_split_visible()
        self.update_split()

    def analyze(self, index, row, col, column):
        analyses = [pane.signal_analysis(pane.tiles[index][0], row, col, column) for pane in self.panes]
        self.panes[0].open_signal_analysis_window(analyses, self.paths)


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
