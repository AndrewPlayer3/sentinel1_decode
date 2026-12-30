"""Run with python -m unittest discover -s tests after building s1_write."""

import json
import os
from pathlib import Path
import struct
import subprocess
import tempfile
import unittest


WRITER = Path(__file__).resolve().parents[1] / "bin" / (
    "s1_write.exe" if os.name == "nt" else "s1_write"
)


def make_packets(path, swath, rows, mixed=False, alternating_iq=False):
    # A repeating subcommutated state vector, followed by bypass-mode samples.
    words = struct.pack(">dddfff", 7100000, 0, 0, 0, 7500, 0) + bytes(36)
    words += struct.pack(">Q", 100 << 24)
    with path.open("wb") as stream:
        for i in range(rows):
            header = bytearray(62)
            index = (i - 1) % 40
            struct.pack_into(">IH", header, 0, 101, 100)
            struct.pack_into(">B2s", header, 20, index + 1, words[2*index:2*index+2])
            struct.pack_into(">I", header, 27, i)
            header[34] = 8  # range decimation
            header[37] = 90  # ramp magnitude
            header[42] = 10  # pulse length
            header[43] = 10  # rank
            header[44:47] = (21000).to_bytes(3, "big")
            header[53] = 64  # VV
            struct.pack_into(">H", header, 54, (i % 1000) // 2)
            quads = 48 if mixed and i < 50 else 64
            struct.pack_into(">BH", header, 58, swath, quads)
            payload = b"\x01" * (quads * 5)
            if alternating_iq:
                # One FDBAQ block per pulse. BRC 0, threshold 0, with alternating
                # constant rows of 0 and 1-1j. Each channel ends on a word boundary.
                header[31] = 12
                real, imag = ("010", "110") if i % 2 else ("00", "00")
                channels = ("000" + real * quads, real * quads,
                            "00000000" + imag * quads, imag * quads)
                payload = b""
                for bits in channels:
                    bits += "0" * (-len(bits) % 16)
                    payload += int(bits, 2).to_bytes(len(bits) // 8, "big")
            stream.write(struct.pack(">IH", 0, 61 + len(payload)) + header + payload)


class MetadataTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.source = self.root / 'input "sample".dat' if os.name != "nt" else self.root / "sample.dat"

    def process(self, swath, level, burst=None):
        command = ["save_swath_as_cf32", swath] if burst is None else [
            "save_burst_as_cf32", swath, str(burst)
        ]
        result = subprocess.run(
            [WRITER, *command, level, self.source, self.root / f"{level}.cf32"],
            env=dict(os.environ, OMP_NUM_THREADS="2"), capture_output=True, text=True, timeout=30
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.processing_log = result.stdout.splitlines()
        path, = self.root.glob(f"{level}_*.json")
        info = json.loads(path.read_text())
        self.assertEqual(info["source_file"], self.source.name)
        self.assertEqual(info["processing_level"], level)
        self.assertEqual(info["swath"], swath)
        self.assertEqual(info["rows"], sum(g["rows"] for g in info["segments"]))
        self.assertEqual(path.stem, f"{level}_{info['rows']}_{info['cols']}")
        self.assertEqual(path.with_suffix(".cf32").stat().st_size, 8 * info["rows"] * info["cols"])
        return info["segments"]

    def test_burst_dc_removal(self):
        make_packets(self.source, 11, 100, alternating_iq=True)
        self.process("IW2", "raw", burst=0)
        self.process("IW2", "range_compressed", burst=0)
        raw = (self.root / "raw_100_128.cf32").read_bytes()
        self.assertEqual(raw, (struct.pack("ff", 0, 0) * 128 + struct.pack("ff", 1, -1) * 128) * 50)
        data = (self.root / "range_compressed_100_128.cf32").read_bytes()
        # The burst mean leaves opposite nonzero pulses. Per-row centering
        # would erase both, and leaving the bias in would keep the first zero.
        rows = list(struct.iter_unpack("256f", data))
        self.assertTrue(any(rows[0]))
        for even, odd in zip(rows[::2], rows[1::2]):
            self.assertEqual(even, tuple(-value for value in odd))

    def test_stripmap_blocks(self):
        make_packets(self.source, 0, 100, mixed=True)
        for level in ("raw", "range_compressed", "range_doppler", "azimuth_compressed"):
            with self.subTest(level=level):
                a, b = self.process("S1", level)
                self.assertEqual([a["row_offset"], b["row_offset"]], [0, 50])
                self.assertEqual(a["valid_cols"], 96)
                self.assertEqual(a["first_valid_col"], 0 if level == "raw" else 32)
                self.assertEqual(a["polarization"], "VV")
                self.assertAlmostEqual(a["range_spacing_m"], 2.329562, places=5)
                self.assertNotIn("doppler_bandwidth_hz", a)
                self.assertNotIn("doppler_centroid", a)
                if level == "range_doppler":
                    self.assertAlmostEqual(a["doppler_bin_spacing_hz"], a["input_prf_hz"] / 50)
                    self.assertNotIn("azimuth_sampling_rate_hz", a)
                else:
                    self.assertEqual(a["azimuth_sampling_rate_hz"], a["input_prf_hz"])
                    self.assertNotIn("doppler_bin_spacing_hz", a)

    def test_iw_burst(self):
        make_packets(self.source, 11, 2000)
        for level in ("raw", "range_compressed", "range_doppler", "azimuth_compressed"):
            with self.subTest(level=level):
                grid, = self.process("IW2", level, burst=1)
                self.assertEqual(grid["source_index"], 1)
                self.assertEqual(grid["row_offset"], 0)
                if level == "azimuth_compressed":
                    # The focused duration depends on the configured burst overlap.
                    duration = next(float(line.split()[-1]) for line in self.processing_log
                                    if line.startswith("Duration: "))
                    self.assertAlmostEqual(grid["rows"] / grid["azimuth_sampling_rate_hz"],
                                           duration, delta=1e-5)
                    self.assertNotEqual(grid["input_prf_hz"], grid["azimuth_sampling_rate_hz"])
                    self.assertIn("azimuth_start_offset_s", grid)
                    fit = grid["doppler_centroid"]
                    c0, c1, c2 = fit["coefficients"]
                    dt = fit["end_time_s"] - fit["reference_time_s"]
                    self.assertAlmostEqual(dt, grid["valid_cols"] / grid["range_sampling_rate_hz"], places=14)
                    endpoints = next(line.split(": ")[1] for line in self.processing_log
                                     if line.startswith("Unwrapped F_DC:"))
                    near, far = map(float, endpoints.split(","))
                    self.assertAlmostEqual(c0, near, delta=0.001)
                    self.assertAlmostEqual(c0 + dt * (c1 + dt * c2), far, delta=0.001)
                else:
                    self.assertNotIn("azimuth_start_offset_s", grid)
                    self.assertNotIn("doppler_centroid", grid)

    def test_metadata_failure(self):
        make_packets(self.source, 0, 100)
        (self.root / "out_100_128.json").mkdir()
        result = subprocess.run(
            [WRITER, "save_swath_as_cf32", "S1", "raw", self.source, self.root / "out.cf32"],
            capture_output=True, text=True, timeout=30
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Failed to write metadata", result.stderr)
        self.assertNotIn("Data successfully saved", result.stdout)
