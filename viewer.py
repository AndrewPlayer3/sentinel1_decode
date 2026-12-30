import json
import math
import re
import sys
from dataclasses import dataclass, replace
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
    QInputDialog,
    QComboBox,
    QGraphicsRectItem,
    QMessageBox,
)
from PySide6.QtCore import QProcess, QRectF, Qt, Signal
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

    @classmethod
    def from_metadata(cls, fit):
        c0, c1, c2 = fit["coefficients"]
        start, end = fit["reference_time_s"], fit["end_time_s"]
        if not all(math.isfinite(v) for v in (c0, c1, c2, start, end)) or end <= start:
            raise ValueError("Invalid Doppler centroid polynomial")
        return cls((c0, c1, c2), start, end)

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
            segments.append(Segment(g["source_index"], offset, n, first, count, slant, fast, az,
                                    swath, origin, doppler))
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
            if self.measurement_enabled and (self.measure_mode or event.modifiers() & Qt.ShiftModifier):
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


@dataclass
class SwathJob:
    swath: str
    output: Path
    saved: Path | None = None


class CF32Viewer(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("CF32 Amplitude Viewer")
        self.resize(1200, 900)

        self.swath_data = {}
        self.jobs = []
        self.current_row = None

        central = QWidget()
        self.setCentralWidget(central)
        main_layout = QVBoxLayout(central)
        main_layout.setContentsMargins(6, 6, 6, 6)
        top_bar = QHBoxLayout()
        self.open_btn = QPushButton("Open .cf32 file…")
        self.open_btn.clicked.connect(self.open_file)
        top_bar.addWidget(self.open_btn)
        self.process_buttons = []
        for label, level in [
            ("Raw", "raw"),
            ("Range Compress", "range_compressed"),
            ("Azimuth Compress", "azimuth_compressed"),
        ]:
            button = QPushButton(label)
            button.clicked.connect(lambda checked=False, level=level: self.process_dat(level))
            self.process_buttons.append(button)
            top_bar.addWidget(button)
        self.doppler_btn = QPushButton("Plot Doppler")
        self.doppler_btn.clicked.connect(self.plot_doppler)
        self.doppler_btn.setEnabled(False)
        self.doppler_btn.setToolTip("Requires IW azimuth compression with saved Doppler coefficients")
        top_bar.addWidget(self.doppler_btn)
        top_bar.addStretch()
        self.measure_btn = QPushButton("Measure")
        self.measure_btn.setCheckable(True)
        self.measure_btn.setToolTip("Drag a box on the image, or Shift-drag anytime")
        top_bar.addWidget(self.measure_btn)
        self.clear_btn = QPushButton("Clear")
        self.clear_btn.clicked.connect(self.clear_measurement)
        top_bar.addWidget(self.clear_btn)
        self.segment_picker = QComboBox()
        self.segment_picker.hide()
        self.segment_picker.currentIndexChanged.connect(self.select_segment)
        top_bar.addWidget(self.segment_picker)
        self.tiles = []
        self.swath_bounds = {}
        main_layout.addLayout(top_bar)
        self.writer = QProcess(self)
        self.writer.setProcessChannelMode(QProcess.MergedChannels)
        self.writer.readyReadStandardOutput.connect(self.read_writer_output)
        self.writer.finished.connect(self.processing_finished)
        self.writer.errorOccurred.connect(self.writer_error)
        self.status_label = QLabel("No file loaded – left-click: row spectrogram | Shift+click: column spectrogram")
        self.status_label.setAlignment(Qt.AlignLeft | Qt.AlignVCenter)
        main_layout.addWidget(self.status_label)
        self.measurement = QLabel("Shift-drag on the image to measure.")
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
            for button in self.process_buttons:
                button.setEnabled(False)
            self.statusBar().showMessage(
                f"Processing {i}/{len(self.jobs)} • {Path(self.source).name} • {job.swath} • {self.level}…"
            )
            self.writer.start(str(WRITER), [
                "save_swath_as_cf32", job.swath, self.level, self.source, str(job.output)
            ])
            return

        jobs = self.jobs
        self.set_processing_idle()
        if len(jobs) == 1:
            self.load_file(jobs[0].saved)
        else:
            self.load_swaths(jobs, self.level, Path(self.source).name)

    def read_writer_output(self):
        # Keep the final save message and recent diagnostics even on verbose runs.
        self.writer_output = (self.writer_output + bytes(self.writer.readAllStandardOutput()))[-65536:]

    def writer_error(self, error):
        if error == QProcess.FailedToStart:
            self.processing_failed(self.writer.errorString())

    def processing_failed(self, message):
        if len(self.jobs) > 1:
            message = f"{self.active_job.swath} failed. Any completed swaths remain in {self.active_job.output.parent}.\n\n{message}"
        self.set_processing_idle()
        QMessageBox.critical(self, "Processing failed", message)

    def set_processing_idle(self):
        self.jobs = []
        self.statusBar().clearMessage()
        for button in self.process_buttons:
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

    def load_file(self, filename):
        try:
            path = Path(filename)
            level, shape, segments = read_grid(path)
            self.display_grids([(path, shape, segments)], level, path.name)
        except Exception as e:
            QMessageBox.critical(self, "Error loading file", str(e))

    def load_swaths(self, jobs, level, source):
        try:
            grids = []
            for job in jobs:
                _, shape, segments = read_grid(job.saved, job.swath, level, source)
                grids.append((job.saved, shape, segments))
            self.display_grids(grids, level, f"{source} • IW1 + IW2 + IW3")
        except Exception as e:
            QMessageBox.critical(self, "Error loading swaths", str(e))

    def display_grids(self, grids, level, title):
        # Preserve the relative timing of interleaved bursts across swaths.
        origin = min(group[0].origin_ticks for _, _, group in grids)
        segments = []
        arrays = {}
        previews = []
        for path, shape, group in grids:
            data = np.memmap(path, dtype=np.complex64, mode="r", shape=shape)
            arrays[group[0].swath] = data
            previews.append(data[::max(1, shape[0] // 512), ::max(1, shape[1] // 512)].ravel())
            for seg in group:
                start = seg.azimuth.start + (seg.origin_ticks - origin) / 65536
                segments.append(replace(seg, azimuth=replace(seg.azimuth, start=start)))
        overview = 20 * np.log10(np.abs(np.concatenate(previews)[:, None]) + 1e-12)
        low, high = np.nanpercentile(overview, [2, 98])

        plot = self.amp_view.getView()
        for _, tile in self.tiles:
            plot.removeItem(tile)
        self.tiles.clear()
        self.swath_data = arrays
        # Focused samples can precede the first input pulse. Only the main
        # image uses elapsed output time, preserving packet timing in analysis.
        self.image_origin = min(seg.azimuth.start for seg in segments) if level != "range_doppler" else 0
        self.amp_view.setImage(overview.T, autoRange=False, autoLevels=False)
        self.amp_view.setLevels(low, high if high > low else low + 1)
        for seg in segments:
            data = arrays[seg.swath]
            samples = data[seg.row:seg.row + seg.rows, seg.col:seg.col + seg.cols]
            db = np.abs(samples)
            db += 1e-12
            np.log10(db, out=db)
            db *= 20
            tile = SwathImage(db)
            tile.setRect(seg.rect().translated(0, -self.image_origin))
            plot.addItem(tile)
            self.tiles.append((seg, tile))
        self.sync_tiles()
        for _, tile in self.tiles:
            tile.prepare_cache()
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
        plot.setRange(rect=bounds, padding=0)
        self.update_swath_labels()
        self.current_row = None
        self.status_label.setText("Left-click for a row • Shift+click for a column in the selected segment")

    def on_amplitude_clicked(self, event):
        if event.button() != Qt.LeftButton or not self.tiles:
            return
        pos = event.scenePos()
        if not self.amp_view.getView().vb.sceneBoundingRect().contains(pos):
            return
        for seg, tile in reversed(self.tiles):
            if not tile.isVisible():
                continue
            point = tile.mapFromScene(pos)
            if 0 <= point.x() < seg.cols and 0 <= point.y() < seg.rows:
                row, col = seg.row + int(point.y()), seg.col + int(point.x())
                self.analyze(seg, row, col, bool(event.modifiers() & Qt.ShiftModifier))
                return

    def analyze(self, seg, row, col, column):
        data = self.swath_data[seg.swath]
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
        self.open_signal_analysis_window(signal.copy(), x, title, spec, y, rect)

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

        def select_curve():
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
            box.autoRange()

        picker.currentIndexChanged.connect(select_curve)
        select_curve()
        self.show_analysis_window(win)

    def open_signal_analysis_window(self, signal, x, title, spec, frequency, spec_rect):
        """Give each selected signal its own plots, spectrogram and measurement tools."""
        win, layout, measure, clear, zoom, reset, readout = self.analysis_window(title)
        glw = pg.GraphicsLayoutWidget()
        layout.addWidget(glw)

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

        self.show_analysis_window(win)

    def show_analysis_window(self, win):
        win.show()
        if not hasattr(self, "_analysis_windows"):
            self._analysis_windows = []
        self._analysis_windows.append(win)
        win.destroyed.connect(lambda: self._analysis_windows.remove(win))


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
