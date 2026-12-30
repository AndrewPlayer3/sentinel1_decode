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

        def choose_default(parent, title, label, items, current, editable):
            self.assertEqual(items[current], "All Swaths")
            return items[current], True

        with patch.object(v.QFileDialog, "getOpenFileName", return_value=(str(source), "")), \
                patch.object(v.QInputDialog, "getItem", side_effect=choose_default), \
                patch.object(v.QFileDialog, "getExistingDirectory", return_value=str(folder)), \
                patch.object(v.QMessageBox, "critical") as error:
            for button, level in zip(w.process_buttons, ("raw", "range_compressed", "azimuth_compressed")):
                with self.subTest(level=level):
                    button.click()
                    for _ in range(1500):
                        if not w.jobs:
                            break
                        QTest.qWait(20)
                    error.assert_not_called()
                    self.assertFalse(w.jobs)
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
                coefficients=[100 * i, 2e6, -1e10], reference_time_s=0.005, end_time_s=0.0051
            )
        self.json.write_text(json.dumps(self.info))
        w.load_file(self.path)
        self.assertTrue(w.doppler_btn.isEnabled())
        w.doppler_btn.click()
        QTest.qWait(80)
        win = w._analysis_windows[-1]
        picker = win.findChild(v.QComboBox)
        plot = win.findChild(v.pg.PlotWidget)
        first, second = plot.listDataItems()
        x, hz = second.getData()
        v.np.testing.assert_allclose(x[[0, -1]], v.np.array([0.005, 0.0051]) * 299792458 / 2000)
        v.np.testing.assert_allclose(hz[[0, -1]], [100, 200])
        second.sigClicked.emit(second, None)
        self.assertEqual(picker.currentText(), "IW2 • Burst 2")
        self.assertTrue(second.isVisible())
        self.assertFalse(first.isVisible())
        picker.setCurrentIndex(0)
        self.assertTrue(first.isVisible())
        w.segment_picker.setCurrentIndex(2)
        w.doppler_btn.click()
        self.assertEqual(w._analysis_windows[-1].findChild(v.QComboBox).count(), 1)
