"""Offscreen checks for CF32 metadata, axis transforms, and analysis windows."""
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    import viewer as v
    from PySide6.QtTest import QTest
    from PySide6.QtCore import QPointF
except ModuleNotFoundError as exc:
    raise unittest.SkipTest(f"Viewer dependency unavailable: {exc}") from exc


class ViewerTests(unittest.TestCase):
    def test_insar_download_controls(self):
        from types import SimpleNamespace
        from PySide6.QtWidgets import QWidget
        from viewer_insar_panel import InSARPanel
        parent = QWidget()
        parent.paths = [Path('A.cf32'),Path('B.cf32')]
        parent.panes = [SimpleNamespace(tiles=[(SimpleNamespace(rows=100,cols=100),None)])]
        panel = InSARPanel(parent)
        self.assertFalse(panel.auto_orbits.isChecked())
        self.assertFalse(panel.auto_era5.isChecked())
        panel.auto_orbits.setChecked(True)
        self.assertFalse(panel.orbit.isEnabled())
        panel.auto_era5.setChecked(True)
        self.assertEqual(panel.terrain.currentText(),'Automatic DEM')
        panel.auto_era5.setChecked(False)
        self.assertEqual(panel.terrain.currentIndex(),0)
        panel.terrain.setCurrentIndex(1)
        panel.auto_era5.setChecked(True)
        self.assertEqual(panel.terrain.currentIndex(),1)
        panel.terrain.setCurrentIndex(0)
        self.assertFalse(panel.auto_era5.isChecked())
        parent.close()

    @classmethod
    def setUpClass(cls):
        cls.app = v.QApplication.instance() or v.QApplication([])

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "test_256_128.cf32"
        self.json = self.path.with_suffix(".json")
        # A positive 1 MHz tone sampled at 8 MHz.
        row = v.np.exp(2j * v.np.pi * v.np.arange(128) / 8)
        v.np.tile(row, (256, 1)).astype("complex64").tofile(self.path)
        grid = dict(source_index=0, rows=128, row_offset=0, first_valid_col=0,
                    valid_cols=128, range_spacing_m=20, starting_slant_range_m=800000,
                    range_sampling_rate_hz=8e6, first_packet_coarse_time=100,
                    first_packet_fine_time=0, azimuth_sampling_rate_hz=256, input_prf_hz=1024)
        second = dict(grid, source_index=2, row_offset=128, first_valid_col=8, valid_cols=120,
                      first_packet_fine_time=49152, azimuth_start_offset_s=-0.125)
        self.info = dict(schema_version=1, rows=256, cols=128, processing_level="azimuth_compressed",
                         segments=[grid, second])
        self.window = v.CF32Viewer()
        self.window.show()
        self.addCleanup(self.close_window)

    def close_window(self):
        self.window.close()
        self.window.deleteLater()
        QTest.qWait(20)

    def test_geocode_after_focus(self):
        w = self.window
        self.assertFalse(w.geocode_btn.isEnabled())
        self.assertFalse(w.settings.auto_geocode.isChecked())
        self.json.write_text(json.dumps(self.info))
        w.level = 'azimuth_compressed'
        w.settings.auto_geocode.setChecked(True)
        w.jobs = [v.SwathJob('S1',self.path,self.path)]
        with patch.object(w,'geocode_image') as geocode:
            w.run_next_swath()
            geocode.assert_called_once()
        self.assertTrue(w.geocode_btn.isEnabled())
        w.clear_data()
        self.assertFalse(w.geocode_btn.isEnabled())
        self.json.write_text(json.dumps(dict(self.info,processing_level='raw')))
        w.load_file(self.path)
        self.assertFalse(w.geocode_btn.isEnabled())

    def test_required_sidecar(self):
        w = self.window
        with patch.object(v.QMessageBox, "critical") as alert:
            with patch.object(v.QFileDialog, "getOpenFileName", return_value=(str(self.path), "")):
                w.open_btn.click()
            self.assertIn(str(self.json), alert.call_args.args[-1])
            w.active_job = v.SwathJob("IW2", self.path)
            w.jobs = [w.active_job]
            w.writer_output = f"Data successfully saved to {self.path}.\r\n".encode()
            with patch.object(w, "read_writer_output"):
                w.processing_finished(0, v.QProcess.NormalExit)
            self.assertEqual(alert.call_count, 2)
            for invalid in ("{", json.dumps(dict(self.info, rows=10))):
                self.json.write_text(invalid)
                w.load_file(self.path)
            self.assertEqual(alert.call_count, 4)
            self.assertFalse(w.swath_data)

    def test_physical_axes_and_clicks(self):
        self.json.write_text(json.dumps(self.info))
        w = self.window
        with patch.object(v.QMessageBox, "critical") as error:
            w.load_file(self.path)
            error.assert_not_called()
        QTest.qWait(80)
        seg, tile = w.tiles[1]
        self.assertAlmostEqual(seg.slant.start, 800.16)
        self.assertAlmostEqual(seg.azimuth.start, 0.625)
        view = w.amp_view.ui.graphicsView
        pos = view.mapFromScene(tile.mapToScene(QPointF(50.5, 60.5)))
        QTest.mouseClick(view.viewport(), v.Qt.LeftButton, v.Qt.NoModifier, pos)
        QTest.qWait(50)
        self.assertEqual(w.current_row, 188)
        row_plots = w._analysis_windows[-1].findChild(v.pg.GraphicsLayoutWidget)
        spec = next(item for item in row_plots.getItem(4, 0).items if isinstance(item, v.pg.ImageItem))
        peak = v.np.argmax(spec.image[0])
        point = spec.mapToView(QPointF(0.5, peak + 0.5))
        self.assertAlmostEqual(point.x(), 31.5 / 8)
        self.assertAlmostEqual(point.y(), 1)
        QTest.mouseClick(view.viewport(), v.Qt.LeftButton, v.Qt.ShiftModifier, pos)
        QTest.qWait(50)
        glw = w._analysis_windows[-1].findChild(v.pg.GraphicsLayoutWidget)
        readout = w._analysis_windows[-1].centralWidget().layout().itemAt(1).widget()
        for i, unit in enumerate(("a.u.", "dB", "rad", "rad")):
            t, _ = glw.getItem(i, 0).listDataItems()[0].getData()
            glw.getItem(i, 0).vb.measured.emit(v.QRectF(0.1, 1, 0.03, 4))
            self.assertIn("ΔX 0.03 s", readout.text())
            self.assertIn(f"ΔY 4 {unit}", readout.text())
            self.assertEqual(len(t), 128)
            self.assertAlmostEqual(t[0], 0.625)
            self.assertAlmostEqual(t[1] - t[0], 1 / 256)
        column_spec = next(item for item in glw.getItem(4, 0).items if isinstance(item, v.pg.ImageItem))
        self.assertAlmostEqual(column_spec.mapToView(QPointF(0.5, 0.5)).y(), -128)
        self.assertAlmostEqual(spec.mapToView(QPointF(0.5, peak + 0.5)).y(), 1)
        w.segment_picker.setCurrentIndex(1)
        self.assertFalse(tile.isVisible())

    def test_box_tools(self):
        self.json.write_text(json.dumps(self.info))
        w = self.window
        w.load_file(self.path)
        QTest.qWait(100)

        def drag(graphics, box):
            bounds = box.sceneBoundingRect()
            delta = QPointF(bounds.width() / 4, bounds.height() / 5)
            start = graphics.mapFromScene(bounds.center() + delta)
            end = graphics.mapFromScene(bounds.center() - delta)
            expected = v.QRectF(box.mapSceneToView(graphics.mapToScene(start)),
                                box.mapSceneToView(graphics.mapToScene(end))).normalized()
            viewport = graphics.viewport()
            QTest.mousePress(viewport, v.Qt.LeftButton, v.Qt.NoModifier, start)
            QTest.mouseMove(viewport, (start + end) / 2, 30)
            QTest.mouseMove(viewport, end, 30)
            QTest.mouseRelease(viewport, v.Qt.LeftButton, v.Qt.NoModifier, end)
            QTest.qWait(80)
            return expected

        w.measure_btn.click()
        amp = w.amp_view.getView().vb
        rect = drag(w.amp_view.ui.graphicsView, amp)
        self.assertIsNone(w.current_row)
        self.assertIn(f"ΔX {rect.width():.6g} km", w.measurement.text())
        self.assertIn(f"ΔY {rect.height():.6g} s", w.measurement.text())
        seg, _ = w.tiles[0]
        w.analyze(seg, 0, 0, False)
        QTest.qWait(100)
        popup = w._analysis_windows[-1]
        buttons = {b.text(): b for b in popup.findChildren(v.QPushButton)}
        plots = popup.findChild(v.pg.GraphicsLayoutWidget)
        readout = popup.centralWidget().layout().itemAt(1).widget()
        buttons["Measure"].click()
        spec = plots.getItem(4, 0).vb
        rect = drag(plots, spec)
        self.assertIn(f"ΔX {rect.width():.6g} µs", readout.text())
        self.assertIn(f"ΔY {rect.height():.6g} MHz", readout.text())
        self.assertTrue(amp.box.isVisible())
        buttons["Clear"].click()
        self.assertFalse(spec.box.isVisible())
        buttons["Zoom Box"].click()
        self.assertFalse(buttons["Measure"].isChecked())
        box = plots.getItem(2, 0).vb
        rect = drag(plots, box)
        for i in range(5):
            x, y = plots.getItem(i, 0).vb.viewRange()
            v.np.testing.assert_allclose(x, [rect.left(), rect.right()])
            if i == 2:
                v.np.testing.assert_allclose(y, [rect.top(), rect.bottom()])
        buttons["Reset Zoom"].click()
        QTest.qWait(80)
        self.assertGreater(box.viewRect().width(), rect.width())
        buttons["Measure"].click()
        self.assertFalse(buttons["Zoom Box"].isChecked())
        w.analyze(seg, 0, 0, True)
        QTest.qWait(100)
        column = w._analysis_windows[-1]
        plots = column.findChild(v.pg.GraphicsLayoutWidget)
        readout = column.centralWidget().layout().itemAt(1).widget()
        next(b for b in column.findChildren(v.QPushButton) if b.text() == "Measure").click()
        spec = plots.getItem(4, 0).vb
        rect = drag(plots, spec)
        self.assertIn(f"ΔX {rect.width():.6g} s", readout.text())
        self.assertIn(f"ΔY {rect.height():.6g} Hz", readout.text())
        w.segment_picker.setCurrentIndex(1)
        self.assertTrue(spec.box.isVisible())
        self.assertFalse(w.measurement.text())

    def test_existing_output_choices(self):
        w = self.window
        self.json.write_text(json.dumps(self.info))
        base = self.path.with_name("test.cf32")
        with patch.object(v.QFileDialog, "getOpenFileName", return_value=("input.dat", "")), \
                patch.object(v.QInputDialog, "getItem", return_value=("IW2", True)), \
                patch.object(v.QFileDialog, "getSaveFileName", return_value=(str(base), "")) as save, \
                patch.object(w.writer, "start") as start, patch.object(v, "WRITER", self.path):
            def choose(label):
                def click(dialog):
                    next(b for b in dialog.buttons() if b.text() == label).click()
                with patch.object(v.QMessageBox, "exec", click):
                    w.process_dat("raw")

            choose("Cancel")
            self.assertFalse(w.swath_data)
            choose("Open Existing")
            self.assertEqual(next(iter(w.swath_data.values())).shape, (256, 128))
            start.assert_not_called()
            save.return_value = (str(self.path), "")
            choose("Overwrite")
            start.assert_called_once_with(str(self.path), [
                "save_swath_as_cf32", "IW2", "raw", "input.dat", str(base)
            ])

    def test_swath_cache(self):
        from PySide6.QtGui import QImage, QPainter

        # Odd dimensions must retain the last row and column at every scale.
        data = v.np.arange(513 * 1025, dtype="float32").reshape(513, 1025)
        tile = v.SwathImage(data)
        tile.set_colors((0, data.max()), None)
        tile.prepare_cache()
        self.assertEqual(len(tile.previews), 2)
        self.assertEqual(tile.previews[0].image[0, 0], data[:2, :2].mean())
        self.assertEqual(tile.previews[-1].image[-1, -1], data[-1, -1])
        self.assertEqual(tile.boundingRect(), v.QRectF(0, 0, 1025, 513))

        def draw(scale):
            canvas = QImage(600, 300, QImage.Format_RGB32)
            canvas.fill(0)
            painter = QPainter(canvas)
            try:
                painter.scale(scale, scale)
                tile.paint(painter)
            finally:
                painter.end()
            return canvas.pixelColor(80, 80).red()

        with patch.object(tile.previews[0], "render", side_effect=AssertionError("cache miss")):
            self.assertGreater(draw(0.5), draw(0.75))
        tile.set_colors((0, data.max() / 2), None)
        self.assertGreater(draw(0.5), 140)

    def test_waterfall(self):
        w = self.window
        self.assertFalse(w.waterfall_btn.isEnabled())
        self.json.write_text(json.dumps(self.info))
        # Two valid 128/120-sample rows straddle a time gap and eight padding samples.
        samples = v.np.fromfile(self.path, dtype="complex64").reshape(256, 128)
        samples[128:, :8] = 500
        samples.tofile(self.path)
        w.load_file(self.path)
        self.assertTrue(w.waterfall_btn.isEnabled())
        w.analyze(w.tiles[0][0], 127, 0, False)
        w.waterfall_btn.click()
        QTest.qWait(50)
        win = w._analysis_windows[-1]
        panel = win.findChild(v.WaterfallPanel)
        self.assertEqual(panel.row.value(), 127)
        stream = panel.stream
        self.assertEqual(stream.offset(129), 128 * 128 + 120)
        joined = v.np.r_[samples[127], samples[128, 8:]]
        v.np.testing.assert_array_equal(stream.samples(stream.offset(127), stream.offset(129)), joined)
        db, freq, time = stream.spectrum(127, 2, 64)
        index = 128 // 16
        fft = v.np.fft.fftshift(v.np.fft.fft(joined[96:160] * v.np.hanning(64).astype(v.np.float32)))
        v.np.testing.assert_allclose(db[index], 20 * v.np.log10(abs(fft) + 1e-12), atol=0.1)
        self.assertAlmostEqual(freq.values(64)[db[index].argmax()], 1.0)
        self.assertAlmostEqual(time.values(len(db))[index], 2.048)
        panel.bins.setCurrentText("64")
        panel.count.setValue(2)
        self.assertTrue(panel.box.yInverted())
        with patch.object(v.sys, "platform", "darwin"), patch.object(v.QProcess, "start") as play:
            import wave
            panel.listen()
            with wave.open(play.call_args.args[1][0], "rb") as audio:
                self.assertEqual(audio.getframerate(), 48000)
                pcm = v.np.frombuffer(audio.readframes(audio.getnframes()), dtype="<i2")
                v.np.testing.assert_allclose(pcm, joined.real*5000, atol=1)
        panel.markers.click()
        self.assertEqual(len(panel.lines), 1)
        self.assertAlmostEqual(panel.lines[0].value(), 2.048)
        panel.average.click()
        panel.hold.click()
        v.np.testing.assert_allclose(panel.peak, db.max(axis=0))
        v.np.testing.assert_allclose(panel.mean_curve.getData()[1],
                                     10*v.np.log10((10**(db/10)).mean(axis=0)), atol=1e-4)
        panel.speed.setCurrentText("4")
        self.assertEqual(panel.timer.interval(), 250)
        panel.reverse.click()
        panel.advance()
        self.assertEqual(panel.row.value(), 126)
        panel.reverse.click()
        panel.advance()
        panel.reset_peak.click()
        v.np.testing.assert_allclose(panel.peak, db.max(axis=0))
        QTest.keyClick(win, v.Qt.Key_Space)
        self.assertTrue(panel.timer.isActive())
        panel.advance()
        self.assertEqual(panel.row.value(), 128)
        panel.box.measured.emit(v.QRectF(0, 1, 2, 0.25))
        self.assertFalse(panel.timer.isActive())
        self.assertIn("ΔY 0.25 ms", panel.readout.text())
        panel.slider.setValue(255)
        self.assertEqual(panel.row.value(), 255)
        panel.play.click()
        self.assertEqual(panel.row.value(), 0)
        w.clear_btn.click()
        QTest.qWait(60)
        self.assertFalse(w.waterfall_btn.isEnabled())
        self.assertFalse(w._analysis_windows)

    def test_save_and_clear(self):
        import tifffile
        import weakref

        w = self.window
        self.assertFalse(w.save_btn.isEnabled())
        self.json.write_text(json.dumps(self.info))
        samples = v.np.ones((256, 128), dtype="complex64")
        samples[-1] *= 10j
        samples[128] *= v.np.sqrt(10)
        samples.tofile(self.path)
        w.load_file(self.path)
        mapping = weakref.ref(w.swath_data[""])
        w.amp_view.setLevels(0, 20)
        w.segment_picker.setCurrentIndex(1)
        target = self.path.with_suffix(".tif")
        with patch.object(v.QFileDialog, "getSaveFileName", return_value=(str(target), "")), \
                patch.object(v.QMessageBox, "critical") as error:
            w.save_btn.click()
            error.assert_not_called()
            image = tifffile.imread(target)
            self.assertEqual(image.shape, samples.shape)
            self.assertEqual(image.dtype, v.np.uint8)
            self.assertEqual((image[0, 0], image[-1, 0]), (255, 0))
            w.tiff_format.setCurrentIndex(1)
            with patch.object(v.QMessageBox, "question", return_value=v.QMessageBox.Yes):
                w.save_btn.click()
            error.assert_not_called()
            image = tifffile.imread(target)
            self.assertEqual(image.dtype, v.np.float32)
            v.np.testing.assert_allclose(image, 20 * v.np.log10(abs(samples[::-1])), atol=1e-5)
        w.analyze(w.tiles[0][0], 0, 0, False)
        w.clear_btn.click()
        QTest.qWait(60)
        self.assertFalse(w.tiles or w.swath_data or w.swath_bounds or w._analysis_windows)
        self.assertIsNone(mapping())
        self.assertIsNone(w.amp_view.image)
        self.assertFalse(w.save_btn.isEnabled())
        self.assertFalse(w.doppler_btn.isEnabled())
        self.assertEqual(w.segment_picker.count(), 0)
        self.assertTrue(self.path.exists())
        w.load_file(self.path)
        self.assertTrue(w.save_btn.isEnabled())

    def test_tiff_strips_and_cancel(self):
        import tifffile
        data = v.np.ones((1025, 1024), dtype="complex64")
        data[0] *= 10
        target = self.path.with_suffix(".tiff")
        target.write_bytes(b"previous")
        def cancel(row):
            if row:
                raise InterruptedError
        with self.assertRaises(InterruptedError):
            v.write_swath_tiff(target, data, None, cancel)
        self.assertEqual(target.read_bytes(), b"previous")
        v.write_swath_tiff(target, data, None, lambda _: None)
        image = tifffile.imread(target)
        self.assertEqual(image.shape, data.shape)
        self.assertAlmostEqual(image[-1, -1], 20, places=4)

    def test_processing_settings(self):
        w = self.window
        w.settings_btn.click()
        settings = w.settings
        self.assertTrue(settings.isVisible())
        settings.windows["range"][0].setChecked(False)
        settings.windows["azimuth"][1].setValue(0.54)
        settings.compensate_delay.setChecked(True)
        self.assertIn("--compensate-instrument-delay", settings.arguments("range_compressed", "IW2"))
        self.assertIn("--compensate-instrument-delay", settings.arguments("azimuth_compressed", "IW2"))
        self.assertEqual(settings.arguments("raw", "IW2"), [])
        settings.compensate_delay.setChecked(False)
        settings.bandwidth.setValue(305)
        self.assertEqual(settings.arguments("raw", "IW3"), [])
        self.assertEqual(settings.arguments("range_compressed", "IW3"), ["--no-range-window"])
        self.assertNotIn("--doppler-bandwidth", settings.arguments("azimuth_compressed", "S1"))
        with patch.object(v.QFileDialog, "getOpenFileName", return_value=("input.dat", "")), \
                patch.object(v.QInputDialog, "getItem", return_value=("IW2", True)), \
                patch.object(v.QFileDialog, "getSaveFileName", return_value=(str(self.path.parent / "out.cf32"), "")), \
                patch.object(w.writer, "start") as start, patch.object(v, "WRITER", self.path):
            w.process_dat("azimuth_compressed")
            self.assertEqual(start.call_args.args[1][5:], [
                "--no-range-window", "--azimuth-window", "0.54", "--doppler-bandwidth", "305.0"])
        self.assertFalse(settings.isEnabled())
        w.set_processing_idle()
        settings.reset()
        self.assertEqual(settings.arguments("azimuth_compressed", "IW1"), [
            "--range-window", "0.75", "--azimuth-window", "0.8", "--doppler-bandwidth", "330.0"])

    def test_inspector_modes_and_spectra(self):
        self.json.write_text(json.dumps(self.info))
        w = self.window
        w.load_file(self.path)
        QTest.qWait(70)
        seg, tile = w.tiles[0]
        pos = tile.mapToScene(QPointF(17.5, 30.5))
        w.hover_pixel(pos)
        self.assertIn("Row 30  Col 17", w.pixel.text())
        view = w.amp_view.ui.graphicsView
        QTest.mouseClick(view.viewport(), v.Qt.LeftButton, v.Qt.AltModifier, view.mapFromScene(pos))
        self.assertTrue(w.pinned)
        w.hover_pixel(tile.mapToScene(QPointF(1, 1)))
        self.assertIn("Col 17", w.pixel.text())
        QTest.keyClick(w, v.Qt.Key_Escape)
        self.assertFalse(w.pinned)
        vb = w.amp_view.getView().vb
        vb.setRange(rect=seg.rect(), padding=0)
        before = vb.viewRange()
        for i, mode in enumerate(v.MODES):
            QTest.keyClick(w, getattr(v.Qt, f"Key_{i+1}"))
            self.assertEqual(w.mode.currentText(), mode)
            v.np.testing.assert_allclose(vb.viewRange(), before)
            self.assertAlmostEqual(w.tiles[0][1].image[30, 17],
                                   [0, 1, v.np.pi/4, 2**-.5, 2**-.5, 0][i], places=5)
        vb.box.setRect(seg.rect())
        vb.box.show()
        for axes in ((1,), (0,), (0, 1)):
            w.show_spectrum(axes)
            image = w._analysis_windows[-1].centralWidget()
            self.assertEqual(image.image.shape, (128, 128))
            if 1 in axes:
                self.assertEqual(image.image[:, 64].argmax(), 80)
            if 0 in axes:
                self.assertEqual(image.image[80, :].argmax(), 64)
        w.clear_data()
        self.assertFalse(w.target_btn.isEnabled())
        self.assertFalse(w.pixel.text())

    def test_target(self):
        self.json.write_text(json.dumps(self.info))
        x = v.np.arange(128)-64
        impulse = v.np.sinc(x/2)
        data = v.np.outer(impulse, impulse)*v.np.exp(1j*x[:, None]*.7)
        v.np.tile(data, (2, 1)).astype('complex64').tofile(self.path)
        w = self.window
        w.load_file(self.path)
        seg, tile = w.tiles[0]
        w.segment_picker.setCurrentIndex(1)
        QTest.qWait(60)
        result = v.point_response(w.swath_data[seg.swath], seg, (slice(58, 70),)*2)
        for cut in result[2:4]:
            self.assertAlmostEqual(cut.width, 1.772, delta=.02)
            self.assertAlmostEqual(cut.pslr, -13.26, delta=.15)
            self.assertTrue(-11 < cut.islr < -9)
        with self.assertRaises(ValueError):
            v.point_response(w.swath_data[seg.swath], seg, (slice(0, 5),)*2)
        QTest.keyClick(w, v.Qt.Key_T)
        self.assertTrue(w.target_btn.isChecked())
        view = w.amp_view.ui.graphicsView
        start, end = [view.mapFromScene(tile.mapToScene(QPointF(i, i))) for i in (58, 70)]
        QTest.mousePress(view.viewport(), v.Qt.LeftButton, v.Qt.NoModifier, start)
        QTest.mouseMove(view.viewport(), end, 40)
        QTest.mouseRelease(view.viewport(), v.Qt.LeftButton, v.Qt.NoModifier, end)
        QTest.qWait(80)
        popup = w._analysis_windows[-1]
        self.assertIn("Point target", popup.windowTitle())
        spacing = popup.findChild(v.QDoubleSpinBox)
        self.assertEqual(spacing.value(), 0)
        spacing.setValue(10)
        self.assertTrue(any("17.7" in label.text() for label in popup.findChildren(v.QLabel)))
        grids = []
        for value in (13.5, 14.25):
            self.info["segments"][0]["azimuth_spacing_m"] = value
            self.json.write_text(json.dumps(self.info))
            grids.append(v.read_grid(self.path))
        pair = v.ComparisonWindow(w, [self.path]*2, grids)
        pair.show()
        QTest.qWait(100)
        a, b = pair.panes
        a.hover_pixel(a.tiles[0][1].mapToScene(QPointF(64.5, 64.5)), pin=True)
        self.assertTrue(b.pinned)
        self.assertEqual(a.pixel.text(), b.pixel.text())
        a.inspect_target(seg.rect())
        target = a._analysis_windows[-1]
        self.assertEqual([box.value() for box in target.findChildren(v.QDoubleSpinBox)], [13.5, 14.25])
        for value in (13.5, 14.25):
            self.assertTrue(any(f"{result[3].width*value:.3f} m" in label.text()
                                for label in target.findChildren(v.QLabel)))
        canvas = target.findChild(v.pg.GraphicsLayoutWidget)
        self.assertEqual(len(canvas.getItem(1, 0).listDataItems()), 4)
        pair.close()

    def test_compare_tools(self):
        self.json.write_text(json.dumps(self.info))
        second = self.path.with_name("phase.cf32")
        second.with_suffix(".json").write_text(self.json.read_text())
        (2j*v.np.fromfile(self.path, dtype="complex64")).tofile(second)
        paths = [self.path, second]
        pair = v.ComparisonWindow(self.window, paths, list(map(v.read_grid, paths)))
        pair.resize(1050, 760)
        pair.show()
        QTest.qWait(70)
        left, right = pair.panes
        left.bursts.click()
        self.assertTrue(right.bursts.isChecked())
        self.assertEqual(len(left.burst_labels), 2)
        self.assertEqual(len(left.burst_items), 5)  # two outlines, labels, padding
        pair.link.click()
        left.amp_view.setLevels(-15, 8)
        v.np.testing.assert_allclose(right.amp_view.ui.histogram.getLevels(), [-15, 8])
        pair.kind.setCurrentText("Blink")
        QTest.qWait(50)
        self.assertGreater(left.width(), .8*pair.width())
        QTest.keyClick(pair, v.Qt.Key_Space)
        self.assertIs(left.tiles[0][1].partner, right.tiles[0][1])
        pair.kind.setCurrentText("Swipe")
        pair.divider.setValue(801.)
        self.assertIs(left.tiles[0][1].split, pair.divider)
        pair.grab()
        left.hover_pixel(left.tiles[0][1].mapToScene(QPointF(80.5, 50.5)), True)
        self.assertTrue(left.pixel.text().startswith("B"))
        for name, value in zip(v.COMPARISONS, [-6.0206, -v.np.pi/2, 1]):
            pair.kind.setCurrentText(name)
            v.np.testing.assert_allclose(left.tiles[1][1].image, value, atol=1e-5)
            self.assertFalse(pair.link.isEnabled())
        pair.kind.setCurrentIndex(0)
        self.assertTrue(right.isVisible())
        v.np.testing.assert_allclose(left.amp_view.ui.histogram.getLevels(), [-15, 8])
        with patch.object(v.QProgressDialog, "wasCanceled", return_value=True):
            pair.kind.setCurrentIndex(3)
            self.assertEqual(pair.kind.currentIndex(), 0)
        v.np.testing.assert_allclose(left.tiles[1][1].image, 0, atol=1e-5)
        pair.analyze(1, 160, 30, False)
        popup = left._analysis_windows[-1]
        toggle = next(box for box in popup.findChildren(v.QCheckBox) if "Overlay" in box.text())
        plot = popup.findChildren(v.pg.GraphicsLayoutWidget)[0].getItem(1, 0)
        self.assertFalse(plot.listDataItems()[1].isVisible())
        toggle.click()
        self.assertTrue(plot.listDataItems()[1].isVisible())
        pair.close()

    def test_coherence(self):
        rng = v.np.random.default_rng(8)
        a, b = (rng.normal(size=(2, 85, 6500))+1j*rng.normal(size=(2, 85, 6500)))*1e20
        result = v.comparison_array(a, b, v.COMPARISONS[2])
        for row, col in ((0, 0), (78, 1024), (84, 6499)):
            region = v.np.s_[max(0,row-3):row+4, max(0,col-3):col+4]
            expected = abs(v.np.vdot(a[region], b[region])) / (
                v.np.linalg.norm(a[region])*v.np.linalg.norm(b[region]))
            self.assertAlmostEqual(result[row, col], expected, places=5)

    def test_processing_progress(self):
        w = self.window
        w.writer_output = b""
        w.processing_prefix = "Swath 1/3 • IW1"
        with patch.object(w.writer, "readAllStandardOutput", side_effect=[
                b"Reading data\nProcessing bur", b"st 2 of 10\r\nRange Compressing\n",
                b"Processing block 4 of 5\nMetadata saved to example.json.\n"]):
            w.read_writer_output()
            w.read_writer_output()
            self.assertIn("Processing burst 2 of 10", w.statusBar().currentMessage())
            self.assertEqual((w.processing_bar.value(), w.processing_bar.maximum()), (1, 10))
            w.read_writer_output()
            self.assertIn("Finishing output", w.statusBar().currentMessage())
            self.assertEqual(w.processing_bar.value(), 5)

    def test_register_different_grids(self):
        from scipy import ndimage
        from viewer_registration import register
        np = v.np
        rng = np.random.default_rng(12)
        source = np.exp(ndimage.gaussian_filter(rng.standard_normal((360, 600)), 1.2)*2)
        scale = np.array([1.1, 1.25])
        shift = np.array([13.3, 21.2])
        ref = ndimage.affine_transform(source, np.diag(scale), shift, output_shape=(290, 430))
        paths = []
        for i, image in enumerate((ref, source)):
            path = self.path.parent / f"image{i}.cf32"
            image.astype("complex64").tofile(path)
            rows, cols = image.shape
            seg = dict(self.info["segments"][0], rows=rows, valid_cols=cols,
                       azimuth_sampling_rate_hz=500*(scale[0] if i else 1),
                       range_spacing_m=4/(scale[1] if i else 1))
            path.with_suffix(".json").write_text(json.dumps(dict(self.info, rows=rows, cols=cols, segments=[seg])))
            paths.append(path)
        w = self.window
        with patch.object(v.QFileDialog, "getOpenFileName", side_effect=[(str(p), "") for p in paths]), \
                patch.object(v.QMessageBox, "critical") as error:
            w.compare_files()
            error.assert_not_called()
        pair = w._analysis_windows[-1]
        model = pair.matches[0].model
        np.testing.assert_allclose(model[2], shift, atol=.35)
        np.testing.assert_allclose(model[:2], np.diag(scale), atol=.002)
        a, b = pair.panes
        self.assertFalse(b.save_btn.isEnabled())
        self.assertGreater(np.corrcoef(a.tiles[0][1].image.ravel(), b.tiles[0][1].image.ravel())[0, 1], .95)
        pair.link.click()
        np.testing.assert_allclose(np.array(a.amp_view.ui.histogram.getLevels())+pair.gain_db,
                                   b.amp_view.ui.histogram.getLevels(), atol=.01)
        pair.close()
        with self.assertRaisesRegex(ValueError, "annotation XML"):
            register(paths[0], v.read_grid(paths[0]), self.path.with_suffix(".tiff"), None, lambda *_: None)

    def test_fractional_tops_carrier(self):
        from viewer_registration import Burst, resample
        np = v.np
        rows = np.arange(513) - 256
        model = np.array([[1., 0.], [0., 1.], [.375, 0.]])
        for rate in (.08, -.08):
            phase = rate * rows**2 / 2
            data = np.tile(np.exp(1j*phase[:, None]), (1, 16)).astype("complex64")
            burst = Burst(0, 0., (1., 1.), data, 0, 0, None)
            result = np.empty_like(data[:-1])
            resample(burst, model, (0, 0), result.shape, result, lambda _: None)
            # Linear interpolation of the continuous phase has a small
            # constant error for a quadratic chirp.
            expected = np.exp(.5j*rate*(rows[:-1]+.375)**2)
            np.testing.assert_allclose(result[:, 8], expected, atol=.01)

    def test_slc_registration(self):
        import tifffile
        from viewer_registration import slc_bursts
        np = v.np
        # Native TIFF has invalid edge lines and columns. The CF32 contains the valid area.
        z = np.random.default_rng(7).standard_normal((260, 276)).astype("complex64")
        path = self.path.parent/"test.tiff"
        tifffile.imwrite(path, z, photometric="minisblack")
        first = " ".join(["-1"]*2 + ["10"]*256 + ["-1"]*2)
        last = first.replace("10", "265")
        path.with_suffix(".xml").write_text(f"""
            <product><productType>SLC</productType><swath>IW1</swath><polarisation>VV</polarisation>
            <linesPerBurst>260</linesPerBurst><numberOfSamples>276</numberOfSamples>
            <azimuthTimeInterval>0.00390625</azimuthTimeInterval>
            <azimuthPixelSpacing>12.5</azimuthPixelSpacing><rangePixelSpacing>20</rangePixelSpacing>
            <burstList><burst><sensingTime>2025-01-01T00:00:00</sensingTime>
            <firstValidSample>{first}</firstValidSample><lastValidSample>{last}</lastValidSample>
            </burst></burstList></product>""")
        with self.assertRaisesRegex(ValueError, "polarization"):
            slc_bursts(path, "IW1", "VH")
        burst, = slc_bursts(path, "IW1", "VV")
        self.assertEqual((burst.row, burst.col), (2, 10))
        cf = self.path.parent/"target.cf32"
        z[2:-2, 10:-10].tofile(cf)
        grid = dict(self.info["segments"][0], first_packet_coarse_time=1419724818,
                    rows=256, valid_cols=256, polarization="VV")
        info = dict(self.info, swath="IW1", rows=256, cols=256, segments=[grid])
        cf.with_suffix(".json").write_text(json.dumps(info))
        w = self.window
        with patch.object(v.QFileDialog, "getOpenFileName", side_effect=[(str(path), ""), (str(cf), "")]), \
                patch.object(v.QMessageBox, "critical") as error:
            w.compare_files()
            error.assert_not_called()
        pair = w._analysis_windows[-1]
        self.assertEqual(pair.paths[0], cf)
        self.assertEqual(pair.matches[0].source.metres, 12.5)
        self.assertLess(pair.matches[0].residual, .1)
        self.assertEqual(pair.matches[0].source.number, 0)
        pair.close()

    def test_compare(self):
        w = self.window
        self.json.write_text(json.dumps(self.info))
        other = self.path.with_name("other.cf32")
        (2 * v.np.fromfile(self.path, dtype="complex64")).tofile(other)
        sidecar = other.with_suffix(".json")
        sidecar.write_text(self.json.read_text())
        with patch.object(v.QFileDialog, "getOpenFileName", side_effect=[(str(self.path), ""), (str(other), "")]):
            w.compare_btn.click()
        QTest.qWait(80)
        pair = w._analysis_windows[-1]
        a, b = pair.panes
        a.segment_picker.setCurrentIndex(2)
        self.assertEqual(b.segment_picker.currentIndex(), 2)
        x, y = [pane.amp_view.getView().vb for pane in pair.panes]
        x.setRange(xRange=(800.6, 801.5), yRange=(0.7, 1.0))
        v.np.testing.assert_allclose(y.viewRange(), x.viewRange())
        y.translateBy(x=0.03, y=0.01)
        v.np.testing.assert_allclose(x.viewRange(), y.viewRange())
        for pane, modifier in ((b, v.Qt.NoModifier), (a, v.Qt.ShiftModifier)):
            view = pane.amp_view.ui.graphicsView
            pos = view.mapFromScene(pane.tiles[1][1].mapToScene(QPointF(50.5, 60.5)))
            QTest.mouseClick(view.viewport(), v.Qt.LeftButton, modifier, pos)
            QTest.qWait(80)
            graphs = a._analysis_windows[-1].findChildren(v.pg.GraphicsLayoutWidget)
            self.assertEqual(len(graphs), 2)
            first, second = [g.getItem(0, 0) for g in graphs]
            self.assertEqual(len(first.listDataItems()[0].getData()[1]), 120 if pane is b else 128)
            v.np.testing.assert_allclose(2 * first.listDataItems()[0].getData()[1],
                                         second.listDataItems()[0].getData()[1])
            first.setXRange(1, 2, padding=0)
            v.np.testing.assert_allclose(first.viewRange()[0], second.viewRange()[0])
        self.info["segments"][0]["range_spacing_m"] *= 2
        sidecar.write_text(json.dumps(self.info))
        with self.assertRaisesRegex(ValueError, "resolution"):
            v.validate_comparison(v.read_grid(self.path), v.read_grid(other))
        pair.close()

    def test_all_swaths(self):
        from test_cf32_metadata import make_packets

        w = self.window
        folder = self.path.parent / "all swaths"
        folder.mkdir()
        source = self.path.parent / "test input.dat"
        packets = bytearray()
        for i in range(3):
            make_packets(source, 10 + i, 1000)
            block = bytearray(source.read_bytes())
            # Give each swath a different range origin and first packet time.
            packet_size = len(block) // 1000
            for offset in range(6, len(block), packet_size):
                block[offset + 3] += i
                block[offset + 43] += i
            packets.extend(block)
        source.write_bytes(packets)

        messages = []
        w.statusBar().messageChanged.connect(messages.append)

        def choose_default(parent, title, label, items, current, editable):
            self.assertEqual(items[current], "All Swaths")
            return items[current], True

        with patch.object(v.QFileDialog, "getOpenFileName", return_value=(str(source), "")), \
                patch.object(v.QInputDialog, "getItem", side_effect=choose_default), \
                patch.object(v.QFileDialog, "getExistingDirectory", return_value=str(folder)), \
                patch.object(v.QMessageBox, "critical") as error:
            for button, level in zip(w.process_actions, ("raw", "range_compressed", "azimuth_compressed")):
                with self.subTest(level=level):
                    messages.clear()
                    button.trigger()
                    for _ in range(1500):
                        if not w.jobs:
                            break
                        QTest.qWait(20)
                    error.assert_not_called()
                    self.assertFalse(w.jobs)
                    for swath in v.IW_SWATHS:
                        self.assertTrue(any(swath in m and "Processing burst 1 of 1" in m for m in messages))
                    self.assertTrue(any("Writing CF32" in m for m in messages))
                    self.assertFalse(w.processing_bar.isVisible())
                    self.assertEqual(w.segment_picker.currentText(), "All Swaths")
                    self.assertEqual(len(w.tiles), 3)
                    self.assertEqual(w.doppler_btn.isEnabled(), level == "azimuth_compressed")
                    plot = w.amp_view.getView()
                    top = plot.getAxis("top")
                    self.assertTrue(top.isVisible())
                    with patch.object(top, "setTicks", wraps=top.setTicks) as ticks:
                        w.update_swath_labels()
                        labels = ticks.call_args.args[0][0]
                        self.assertEqual([name for _, name in labels], ["IW1", "IW2", "IW3"])
                        first = w.tiles[0][0].rect()
                        plot.setXRange(first.left(), first.right(), padding=0)
                        self.assertEqual([name for _, name in ticks.call_args.args[0][0]], ["IW1"])
                    QTest.qWait(60)
                    first_tile = w.tiles[0][1]
                    bottom = first_tile.mapToScene(QPointF(0.5, 0.5))
                    later = first_tile.mapToScene(QPointF(0.5, 1.5))
                    self.assertLess(later.y(), bottom.y())
                    self.assertAlmostEqual(plot.vb.mapSceneToView(bottom).y(), 0)
                    for i, (seg, tile) in enumerate(w.tiles):
                        self.assertEqual(seg.swath, f"IW{i+1}")
                        self.assertTrue(tile.isVisible())
                        cf32, = folder.glob(f"test input_IW{i+1}_{level}_*.cf32")
                        self.assertTrue(cf32.with_suffix(".json").is_file())
                        if level == "raw":
                            self.assertEqual(seg.azimuth.start, i)
                    w.save_btn.click()
                    error.assert_not_called()
                    self.assertEqual(len(list(folder.glob(f"*_{level}_*.tif"))), 3)
                    w.segment_picker.setCurrentText("IW2")
                    self.assertEqual([tile.isVisible() for _, tile in w.tiles], [False, True, False])

            view = w.amp_view.ui.graphicsView
            QTest.qWait(60)
            pos = view.mapFromScene(w.tiles[1][1].mapToScene(QPointF(64, 500)))
            QTest.mouseClick(view.viewport(), v.Qt.LeftButton, v.Qt.NoModifier, pos)
            QTest.qWait(50)
            self.assertIn("IW2", w._analysis_windows[-1].windowTitle())

            def reuse(dialog):
                next(b for b in dialog.buttons() if b.text() == "Open Existing").click()

            with patch.object(v.QMessageBox, "exec", reuse), patch.object(w.writer, "start") as start:
                w.process_dat("raw")
                start.assert_not_called()
                self.assertEqual(w.segment_picker.currentText(), "All Swaths")
                error.assert_not_called()

    def test_doppler_plot(self):
        w = self.window
        self.json.write_text(json.dumps(self.info))
        w.load_file(self.path)
        self.assertFalse(w.doppler_btn.isEnabled())
        self.info["swath"] = "IW2"
        for i, grid in enumerate(self.info["segments"]):
            grid["doppler_centroid"] = dict(
                coefficients=[100 * i, 2e6, -1e10], reference_time_s=0.005, end_time_s=0.0051,
                fine_estimates=[dict(slant_range_time_s=0.00505, frequency_hz=176,
                                     coherence=0.5, residual_hz=1, weight=0.25)] if i else []
            )
        self.json.write_text(json.dumps(self.info))
        w.load_file(self.path)
        self.assertTrue(w.doppler_btn.isEnabled())
        w.doppler_btn.click()
        QTest.qWait(80)
        win = w._analysis_windows[-1]
        picker = win.findChild(v.QComboBox)
        plot = win.findChild(v.pg.PlotWidget)
        first, second, points = plot.listDataItems()
        x, hz = second.getData()
        v.np.testing.assert_allclose(x[[0, -1]], v.np.array([0.005, 0.0051]) * 299792458 / 2000)
        v.np.testing.assert_allclose(hz[[0, -1]], [100, 200])
        second.sigClicked.emit(second, None)
        self.assertEqual(picker.currentText(), "IW2 • Burst 2")
        self.assertEqual(len(points.points()), 1)
        self.assertTrue(second.isVisible())
        self.assertFalse(first.isVisible())
        picker.setCurrentIndex(0)
        self.assertEqual(len(points.points()), 0)
        self.assertTrue(first.isVisible())
        w.segment_picker.setCurrentIndex(2)
        w.doppler_btn.click()
        self.assertEqual(w._analysis_windows[-1].findChild(v.QComboBox).count(), 1)
