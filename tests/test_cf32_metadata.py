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


def make_packets(path, swath, rows, mixed=False, alternating_iq=False, range_decimation=8, num_quads=64):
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
            header[34] = range_decimation
            header[37] = 90  # ramp magnitude
            header[42] = 10  # pulse length
            header[43] = 10  # rank
            header[44:47] = (21000).to_bytes(3, "big")
            header[53] = 64  # VV
            struct.pack_into(">H", header, 54, (i % 1000) // 2)
            quads = 48 if mixed and i < 50 else num_quads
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

    def process(self, swath, level, burst=None, options=()):
        command = ["save_swath_as_cf32", swath] if burst is None else [
            "save_burst_as_cf32", swath, str(burst)
        ]
        result = subprocess.run(
            [WRITER, *command, level, self.source, self.root / f"{level}.cf32", *options],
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
        self.calibration = info["instrument_calibration"]
        return info["segments"]

    def test_calibration_sequences(self):
        # A delayed chirp in each channel cancels through the spectral ratios
        # down to one delayed chirp. Use bypass-mode signed magnitude I/Q.
        import cmath
        import math
        fs, ref = 112.6041667, 37.53472224
        rate = 2840 * ref**2 / 2097152
        start = -21824 * ref / 16384 + rate / (4 * ref)
        wave = [0j] * 6048
        for i in range(int(1700 * fs / ref)):
            t = i / fs
            wave[48+i] = 400 * cmath.exp(2j*math.pi*t*(start + rate*t/2))

        def encode(sign):
            samples = (round(sign * value) for part in ("real", "imag") for offset in (0, 1)
                       for value in (getattr(z, part) for z in wave[offset::2]))
            bits = "".join(f"{abs(x) + (512 if x < 0 else 0):010b}" for x in samples)
            return int(bits, 2).to_bytes(len(bits)//8, "big")

        payloads = [encode(1), encode(-1)]
        for full in (False, True):
            make_packets(self.source, 11, 100, range_decimation=0, num_quads=128)
            # Leave room for a 48-sample advance in the range FFT padding.
            echo = bytearray(self.source.read_bytes())
            for offset in range(0, len(echo), 68+128*5):
                echo[offset+6+42] = 24
            self.source.write_bytes(echo)
            groups = ([(8, 12), (15, 8), (9, 20), (10, 20), (11, 20), (12, 40)]
                      if full else [(9, 20), (8, 12), (11, 8), (10, 20)])
            with self.source.open("ab") as stream:
                pri = 100
                for kind, count in groups + [groups[0]]:  # truncated second cycle
                    for j in range(count):
                        header = bytearray(62)
                        struct.pack_into(">I", header, 27, pri)
                        struct.pack_into(">HH", header, 36, 32768+2840, 21824)
                        header[40:43] = (1700).to_bytes(3, "big")
                        header[53] = 192
                        header[57] = kind << 4
                        struct.pack_into(">BH", header, 58, 43 if kind == 9 else 93, 3024)
                        data = payloads[0 if kind == 12 else j % 2]
                        stream.write(struct.pack(">IH", 0, 61+len(data)) + header + data)
                        pri += 1
            self.process("IW2", "raw", burst=0)
            cal = self.calibration
            self.assertEqual(cal["status"], "estimated")
            self.assertFalse(cal["applied"])
            self.assertEqual(cal["valid_sequences"], 1)
            self.assertEqual(cal["rejected_sequences"], 1)
            self.assertEqual("apdn" in cal["method"], full)
            self.assertAlmostEqual(cal["sequences"][0]["peak_samples"], 48, delta=.002)
            self.assertAlmostEqual(cal["instrument_delay_s"], 48 / (fs*1e6), delta=2e-11)

            flag = ("--compensate-instrument-delay",)
            raw, = self.process("IW2", "raw", burst=0, options=flag)
            self.assertFalse(self.calibration["applied"])
            original, = self.process("IW2", "range_compressed", burst=0)
            path = self.root / "range_compressed_100_256.cf32"
            before = struct.unpack_from("512f", path.read_bytes())
            corrected, = self.process("IW2", "range_compressed", burst=0, options=flag)
            after = struct.unpack_from("512f", path.read_bytes())
            self.assertTrue(self.calibration["applied"])
            self.assertEqual(original["starting_slant_range_m"], corrected["starting_slant_range_m"])
            expected = before[96:]
            self.assertGreater(max(map(abs, expected)), 0)
            self.assertLess(max(abs(x-y) for x,y in zip(expected, after)), .005*max(map(abs, expected)))

    def test_delay_requires_calibration(self):
        make_packets(self.source, 11, 100)
        result = subprocess.run([WRITER, "save_burst_as_cf32", "IW2", "0", "range_compressed",
                                 self.source, self.root / "out.cf32", "--compensate-instrument-delay"],
                                capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("requires valid calibration", result.stderr)
        self.assertFalse(list(self.root.glob("*.cf32")))

    def test_range_reference(self):
        # Ten pulse-length ticks give 17 samples at decimation 8 and 12 at 9.
        for decimation, lag in ((8, 9), (9, 6)):
            with self.subTest(decimation=decimation):
                make_packets(self.source, 11, 100, range_decimation=decimation)
                raw, = self.process("IW2", "raw", burst=0)
                self.assertEqual(self.calibration["status"], "unavailable")
                self.assertNotIn("instrument_delay_s", self.calibration)
                start = (10 * 21000 + 40) / 37.53472224e6 * 299792458 / 2
                self.assertAlmostEqual(raw["starting_slant_range_m"], start, places=6)
                for level in ("range_compressed", "range_doppler"):
                    grid, = self.process("IW2", level, burst=0)
                    self.assertAlmostEqual(grid["starting_slant_range_m"],
                                           start - lag * raw["range_spacing_m"], places=6)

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

    def test_window_options(self):
        make_packets(self.source, 11, 1000, alternating_iq=True, num_quads=128)

        def focus(*options):
            grid, = self.process("IW2", "azimuth_compressed", 0, options)
            return grid, next(self.root.glob("azimuth_compressed_*.cf32")).read_bytes()

        grid, baseline = focus()
        self.assertEqual(grid["doppler_bandwidth_hz"], 330)
        self.assertEqual(grid["range_window_coefficient"], 0.65)
        self.assertEqual(grid["azimuth_window_coefficient"], 0.80)
        _, explicit = focus("--range-window", "0.65", "--azimuth-window", "0.80")
        self.assertEqual(baseline, explicit)
        grid, rectangular = focus("--no-azimuth-window")
        self.assertEqual(grid["azimuth_window"], "none")
        self.assertNotEqual(baseline, rectangular)
        grid, untapered = focus("--no-range-window", "--no-azimuth-window")
        self.assertEqual(grid["range_window"], "none")
        self.assertNotEqual(rectangular, untapered)
        grid, custom = focus("--range-window=0.54", "--azimuth-window", "0.6",
                             "--doppler-bandwidth", "300")
        self.assertEqual(grid["range_window"], "hamming")
        self.assertEqual(grid["azimuth_window_coefficient"], 0.6)
        self.assertEqual(grid["doppler_bandwidth_hz"], 300)
        self.assertNotEqual(baseline, custom)

    def test_invalid_window_options(self):
        for flag in ("--range-window", "--azimuth-window=0.4", "--range-window=1.1",
                     "--doppler-bandwidth=nan", "--doppler-bandwidth=0", "--range-window=0.5x"):
            with self.subTest(flag=flag):
                result = subprocess.run([WRITER, "save_swath_as_cf32", flag],
                                        capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Error:", result.stderr)

    def test_partial_sweep(self):
        make_packets(self.source, 11, 1900)
        grid, = self.process("IW2", "azimuth_compressed", burst=1)
        self.assertEqual(grid["input_rows"], 900)
        # The 900-pulse prefix is centered 50 pulses before the full sweep.
        expected = 2 * 7500 * (449 * 0.036 / 1023) * 50 / (900 * (299792458 / 5405000454.33435))
        self.assertAlmostEqual(grid["doppler_centroid"]["steering_offset_hz"], expected)

    def test_iw3_range_phase(self):
        # Constant fast-time samples, alternating between pulses. At IW3's
        # sampling rate the full carrier would wrap into the opposite half-plane.
        make_packets(self.source, 12, 1000, alternating_iq=True, range_decimation=9, num_quads=128)
        self.process("IW3", "azimuth_compressed", burst=0)
        data = next(self.root.glob("azimuth_compressed_*.cf32")).read_bytes()
        correlation = 0j
        for row in struct.iter_unpack("512f", data):
            samples = [complex(i, q) for i, q in zip(row[::2], row[1::2])]
            # Ignore the padded pulse edges.
            correlation += sum(b * a.conjugate() for a, b in zip(samples[32:-33], samples[33:-32]))
        self.assertGreater(correlation.real, abs(correlation.imag))

    def test_stripmap_burst_matches_swath(self):
        make_packets(self.source, 0, 101, alternating_iq=True, num_quads=128)
        level = "azimuth_compressed"
        burst, = self.process("S1", level, burst=0)
        self.assertNotIn("doppler_centroid", burst)
        binary = next(self.root.glob("azimuth_compressed_*.cf32"))
        before = binary.read_bytes()
        self.assertTrue(any(before))
        swath, = self.process("S1", level)
        self.assertEqual(burst, swath)
        self.assertEqual(before, binary.read_bytes())

    def check_spacing(self, grid):
        # make_packets has a single equatorial state. Its right-looking footprint
        # is close to the equator, giving a near-equatorial circular projection.
        r = grid["starting_slant_range_m"] + (grid["first_valid_col"] + grid["valid_cols"]/2)*grid["range_spacing_m"]
        speed = 7500 * (7100000**2 + 6378137**2 - r**2) / (2 * 7100000**2)
        self.assertAlmostEqual(grid["azimuth_spacing_m"] * grid["azimuth_sampling_rate_hz"],
                               speed, delta=0.2)

    def test_stripmap_blocks(self):
        make_packets(self.source, 0, 100, mixed=True)
        for level in ("raw", "range_compressed", "range_doppler", "azimuth_compressed"):
            with self.subTest(level=level):
                a, b = self.process("S1", level)
                for segment in (a, b):
                    if level == "azimuth_compressed":
                        self.check_spacing(segment)
                    else:
                        self.assertNotIn("azimuth_spacing_m", segment)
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
                    self.check_spacing(grid)
                    # The focused duration depends on the configured burst overlap.
                    duration = next(float(line.split()[-1]) for line in self.processing_log
                                    if line.startswith("Duration: "))
                    self.assertAlmostEqual(grid["rows"] / grid["azimuth_sampling_rate_hz"],
                                           duration, delta=1e-5)
                    self.assertNotEqual(grid["input_prf_hz"], grid["azimuth_sampling_rate_hz"])
                    self.assertIn("azimuth_start_offset_s", grid)
                    self.assertEqual(grid["azimuth_window_coefficient"], 0.80)
                    fit = grid["doppler_centroid"]
                    c0, c1, c2 = fit["coefficients"]
                    dt = fit["end_time_s"] - fit["reference_time_s"]
                    self.assertAlmostEqual(dt, (grid["valid_cols"] - 1) / grid["range_sampling_rate_hz"], places=14)
                    self.assertAlmostEqual(fit["reference_time_s"] * 299792458 / 2,
                                           grid["starting_slant_range_m"], places=6)
                    self.assertEqual(len(fit["fine_estimates"]), 50)
                    for e in fit["fine_estimates"]:
                        t = e["slant_range_time_s"] - fit["reference_time_s"]
                        self.assertTrue(0 < t < dt)
                        self.assertTrue(0 <= e["coherence"] <= 1)
                        self.assertTrue(0 <= e["weight"] <= e["coherence"] ** 2 + 1e-12)
                        self.assertAlmostEqual(e["residual_hz"], e["frequency_hz"] -
                                               (c0 + t * (c1 + t * c2)), places=6)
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
