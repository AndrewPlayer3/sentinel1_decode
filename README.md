# sentinel1_decode
For additional information on Level-0 product decoding, see the [SAR Space Packet Protocol Data Unit Specification](https://sentinels.copernicus.eu/documents/247904/2142675/Sentinel-1-SAR-Space-Packet-Protocol-Data-Unit.pdf) and the [Sentinel-1 Level-0 Data Decoding Package](https://sentinel.esa.int/documents/247904/0/Sentinel-1-Level-0-Data-Decoding-Package.pdf/a8742c59-4914-40c4-8309-c77515649f17).

## Table of Contents

* [Introduction](#introduction)
* [Commands and Examples](#commands)
  * [Image Formation](#image-formation-and-saving-images)
  * [Packet Information and Performance Testing](#packet-information)
* [Results with Point Targets](#results-with-point-targets)
* [Compiling](#compiling)
   * [Requirements](#requirements)
   * [Build and verify](#build-and-verify)
   * [Troubleshooting](#troubleshooting)

## Introduction
**sentinel1_decode** is a C++ program/library for quickly decoding Level-0 Raw data from the Sentinel-1 satellite, and forming Level-1 SLC images. Currently, image formation for stripmap, IW swaths, and IW bursts mostly works for visual analysis, but won't have accurate phase and may contain some ambiguities. I am creating this as an education experience for myself, and because there isn't a good fast, simple, and robust program for decoding this data in a way that allows you to get the intermediate products and signals.

On my PC (Ryzen 9900x and 64GB DDR5 RAM), azimuth compressing a full stripmap image takes around 1 minute, and uses ~52GB of RAM. Azimuth compressing an IW mode swath takes approximately 2 minutes, and uses ~27GB of RAM. A burst takes about 30 seconds and uses ~20GB of RAM. Memory usage will go down as I move from `double` to `float` where possible. Decoding the raw data for a swath takes only a couple seconds.

Check out these other projects which were very helpful:</br>
[Rich Hall's sentinel1decoder (Python)](https://github.com/Rich-Hall/sentinel1decoder)</br>
[Rich Hall's sentinel1Level0DecodingDemo (Python/Jupyter)](https://github.com/Rich-Hall/sentinel1decoder)</br>
[jmfriedt's sentinel1_level0 (Matlab)](https://github.com/jmfriedt/sentinel1_level0)</br>

## Commands
### Image Formation and Saving Images
```bash
$ bin/s1_write --help
spectrogram [swath] [burst_num] [azimuth_line] [in_path] [out_path]
burst [swath] [burst_num] [in_path] [out_path]
swath [swath] [in_path] [out_path]
range_compressed_burst [swath] [burst_num] [in_path] [out_path]
range_compressed_swath [swath] [in_path] [out_path]
range_doppler_burst [swath] [burst_num] [in_path] [out_path]
range_doppler_swath [swath] [in_path] [out_path]
azimuth_compressed_burst [swath] [burst_num] [in_path] [out_path]
azimuth_compressed_swath [swath] [in_path] [out_path]
azimuth_compressed_burst_eccm [swath] [burst_num] [detection_threshold] [mitigation_threshold] [in_path] [out_path]
azimuth_compressed_swath_eccm [swath] [detection_threshold] [mitigation_threshold] [in_path] [out_path]
save_burst_as_cf32 [swath] [burst_num] [processing_level] [in_path] [out_path]
save_swath_as_cf32 [swath] [processing_level] [in_path] [out_path]
Scaling Options: [--norm_log|--norm|--mag|--real|--imag]
```
#### Windowing and Doppler bandwidth

The compression commands in `s1_write` accept the following optional settings for TIFF and CF32 output. The default coefficients are **0.65 in range** and **0.80 in azimuth**, with a 330 Hz TOPSAR Doppler bandwidth.

| Option | Effect |
| --- | --- |
| `--range-window ALPHA` | Set the range replica chirp taper for range compression and subsequent stages. |
| `--no-range-window` | Disable the range taper. |
| `--azimuth-window ALPHA` | Set the azimuth taper for Stripmap or TOPSAR focusing. |
| `--no-azimuth-window` | Disable the azimuth taper while retaining the TOPSAR bandwidth limit. |
| `--compensate-instrument-delay` | Advance echoes during range compression using measured calibration. Disabled by default. |
| `--doppler-bandwidth HZ` | Set the full TOPSAR azimuth processing bandwidth in Hz, greater than zero and below the input PRF. |

The generalized cosine coefficient ranges from 0.5 (Hann) through 0.54 (Hamming) to 1 (rectangular, equivalent to disabling the taper). Larger coefficients soften the taper. If you specify multiple settings for the same axis, the last one wins.

```bash
bin/s1_write save_swath_as_cf32 IW2 azimuth_compressed input.dat focused.cf32 \
    --range-window 0.54 --azimuth-window 0.6 --doppler-bandwidth 300
bin/s1_write save_burst_as_cf32 IW3 7 azimuth_compressed input.dat rectangular.cf32 \
    --no-range-window --no-azimuth-window
```

#### Range migration during azimuth compression

Both IW and Stripmap use secondary range compression (SRC) at the center slant range of each burst or block. Range cell migration correction (RCMC) then resamples the complex range line at each local migration delay using a 24-tap Lanczos kernel with 1,024 fractional steps. Samples outside the recorded range are treated as zero. Process the full swath for Stripmap data with multiple range widths so each block is focused separately.

Regenerate older azimuth-compressed products before comparing pixel positions. Earlier Stripmap processing cropped the range spectrum before the inverse FFT, changing the effective range scale.

#### Independent radiometric calibration for IW VV

Build `s1_write` and focus the Level-0 file as usual. Obtain the mission and date
appropriate [AUX_CAL](https://sar-mpc.eu/adf/aux_cal/),
[AUX_INS](https://sar-mpc.eu/adf/aux_ins/) and [AUX_PP1](https://sar-mpc.eu/adf/aux_pp1/)
SAFE ZIPs. Use a single acquisition, with one uncalibrated CF32 and JSON sidecar
per swath. The optional DEM should be an EPSG:4326 raster of WGS84 ellipsoidal
heights in metres covering the scene. Omitting it uses the ellipsoid.

```sh
python l0_radiometry.py scene.dat cal.zip ins.zip pp1.zip independent.json \
    focused/*IW*azimuth_compressed*.cf32 --dem dem.tif --apply-to calibrated
```

The script uses only the sidecars, the auxiliary files, terrain and the output of
`bin/s1_write calibration_power scene.dat` for gain estimation. No GRD input is
needed. Omit `--apply-to` to generate only the profile. The same JSON works with
`s1_write --radiometric-profile` on the same raw acquisition, burst indices and
processing settings. Use a fresh directory for calibrated copies.

The Level-0 replica correlation magnitudes measure relative drift. The AUX_INS
nominal PG model anchors the scale. The processor interpolates drift at burst
centres, accounts for matched-filter and FFT gain, range spreading, the elevation
pattern, TOPS azimuth bandwidth and steering, and applies a per-line element
pattern correction. The resulting complex samples preserve phase and have
estimated sigma nought power. The method assumes a constant nominal PG model
and stable receiver settings. It does not implement full IPF replica reconstruction
for absolute gain or thermal-noise subtraction. Validate new acquisitions and
select the auxiliary validity dates manually.

#### GRD reference transfer for IW

Use a matching Sentinel-1 IW GRD high-resolution measurement TIFF, its product annotation
XML and its calibration XML for the **same acquisition and polarization**. Start with
uncalibrated, azimuth-compressed CF32 swaths and their JSON sidecars. The Python helper
uses NumPy, SciPy and GDAL. This example assumes the original processing used a 0.75
range window, a 0.80 azimuth window, 330 Hz bandwidth and no instrument delay correction.

```sh
python radiometry.py measurement/iw-vv.tiff annotation/iw-vv.xml \
    annotation/calibration/calibration-iw-vv.xml profile.json \
    focused/*IW*azimuth_compressed*.cf32 --apply-to calibrated

# Alternatively, apply the saved profile as part of focusing.
bin/s1_write save_swath_as_cf32 IW2 azimuth_compressed scene.dat iw2.cf32 \
    --range-window 0.75 --radiometric-profile profile.json
```

Omit `--apply-to` to create just the profile. The processor also accepts the profile for
`save_burst_as_cf32`. Without it the existing amplitude scale is unchanged. Use the original
Level-0 basename and identical window, bandwidth and delay settings. The sidecar's
`radiometry` object records the reference, profile and power convention. Calibrated
linear sigma nought is `abs(z)**2`. For multilooking, average linear power before
converting to dB. Geocode the calibrated copies as usual.

This is empirical GRD reference transfer specific to the scene. The helper interpolates the
GRD sigmaNought LUT, averages squared DN/LUT ratios, and matches cells by azimuth
time and slant range. It estimates median power differences in 1 km slant-range bins
on even-indexed bursts, smooths the gains and reports errors on odd-indexed bursts.
It requires overlap with both groups and broad range coverage. Gains are constant
beyond the outer fitted nodes, so partial echoes near the edges are less reliable.
The processor multiplies complex samples by `10**(gain_db/20)`. The transfer does
not remove thermal noise, correct local terrain illumination or provide independent
instrument calibration. Refit after changing processing settings or amplitude scaling.

#### CF32 metadata

Both CF32 commands automatically write a JSON file with the same base name as the binary output. For example, if the output has 1,000 rows and 128 columns, the first command below produces `burst_1000_128.cf32` and `burst_1000_128.json`.

```bash
bin/s1_write save_burst_as_cf32 IW2 0 raw input.dat burst.cf32
bin/s1_write save_swath_as_cf32 IW2 azimuth_compressed input.dat focused.cf32
```

The top-level `instrument_calibration` object reports an acquisition-wide estimate from the Level-0 calibration packets. It is shared across bursts and swaths. The estimator supports the two IW VV 100 MHz calibration layouts tested on Sentinel-1A and Sentinel-1D. It combines the phase-coded TX, RX and EPDN pulses, including TA and the uncoded APDN average for the five-channel layout. The replica is restricted to ±47 MHz and correlated with the nominal chirp. The fractional peak is measured from the first calibration sample.

When `status` is `estimated`, `instrument_delay_s` is the mean of the accepted sequences, `delay_stddev_s` is their population standard deviation, and `range_equivalent_m` is half the speed of light times the mean delay. Sequence records give the first PRI, fractional peak, delay and correlation peak-to-RMS ratio. Incomplete cycles and weak peaks are rejected. The spread measures repeatability only. Missing or unsupported data produce a status without a numeric delay.

Instrument delay compensation is off by default. Pass `--compensate-instrument-delay` to `s1_write`, select **Correct instrument delay** in the viewer processing settings, or set `ProcessingOptions::compensate_instrument_delay` in C++. During range compression, the processor advances the echo by the measured fractional delay with a phase ramp in the padded range spectrum. The output range grid stays fixed. Do not subtract the delay again from the metadata coordinates. Raw samples remain unchanged. If a compressed product is requested with compensation and no usable calibration is available, processing fails with an error.

The JSON fields `requested` and `applied` distinguish the setting from the actual correction. Reprocess existing files to change the correction. C++ callers can inspect `decoder.calibration().sequences` for the complex time-domain replicas. JSON stores their measurements only.

The CF32 file contains row-major complex samples (real and imaginary float32 pairs) without a header. The viewer requires the matching JSON file in the same directory, including when opening a newly processed file. Schema version 1 records the source filename, swath, processing level, radar frequency, output dimensions and a `segments` array. Each segment describes one output burst or stripmap block. Use its own sampling rates and offsets when plotting across burst boundaries.

- `source_index` identifies the original zero-based burst or block. `row_offset` and `rows` locate it in the output.
- `starting_slant_range_m` is the nominal slant range at column zero. Add the column index times `range_spacing_m` to get the range in metres. Only `valid_cols` columns starting at `first_valid_col` contain data.
- `input_prf_hz` describes acquisition. For time-domain products, use `azimuth_sampling_rate_hz` for the output rows. Focused TOPS segments also give `azimuth_start_offset_s` relative to the first input pulse. The first packet's coarse and fine time fields are raw header values.
- Compressed segments record the applicable `range_window` and `azimuth_window` names and their `*_window_coefficient` values. Focused IW bursts also record `doppler_bandwidth_hz`. The default azimuth taper across the deramped Doppler band reduces azimuth sidelobes while broadening the main lobe. The window has unit gain at band center, without peak amplitude compensation.
- For `range_doppler`, use `first_doppler_bin_hz` and `doppler_bin_spacing_hz` with the row index relative to the segment start.

Run `python viewer.py` to open a CF32 pair or process a DAT file. The main image shows slant range in kilometres and elapsed azimuth time increasing upward from zero at the first output sample. Gaps between bursts are left blank. Use the segment selector to isolate one burst or stripmap block. Range-Doppler products display one segment at a time with a Doppler frequency axis in Hz.

**All Swaths** is the default for Raw, Range Compress and Azimuth Compress. Select an IW DAT file, then create or choose a folder in the folder picker. The viewer processes IW1, IW2 and IW3 in sequence and saves one CF32/JSON pair per swath, such as `scene_IW2_raw_18547_24168.cf32` and `scene_IW2_raw_18547_24168.json`. Choose **Open Existing** for any matching swath you want to reuse. To process stripmap data, choose the individual stripmap swath instead.

The combined view uses the earliest output sample across all swaths as time zero and labels each swath above its slant range. Column analysis retains the original time reference relative to the earliest input pulse. Use the selector to show one swath or segment, including areas covered by another swath in the combined view.

Each selection opens a separate analysis window with the spectrogram below the amplitude, power, wrapped phase and unwrapped phase plots.

- **Left-click** a row for fast time in µs from its first valid sample and range frequency in MHz.
- **Shift+click** a column for azimuth time in seconds and Doppler frequency in Hz within the clicked segment. For range-Doppler products the corresponding axes are Doppler frequency in Hz and delay in seconds.
- On the image, spectrogram, or pop-up plots, **Shift+drag** or enable **Measure** and drag a box. On a row spectrogram, enclose a chirp to read its duration (ΔX in µs) and bandwidth (ΔY in MHz). Use **Clear box** on the main image or **Clear** in a plot pop-up to remove the box.
- In a pop-up, enable **Zoom Box** and drag over a region to fill that plot. All five plots follow the selected horizontal range. Only the selected plot changes its vertical range. **Reset Zoom** restores the full view. Toggle the active tool off to pan again.

#### Image controls and shortcuts

Open **Process DAT** for Raw, Range Compress and Azimuth Compress. The File, Process, View and Analysis menus list shortcuts. Use Command in place of Ctrl on macOS.

| Keys | Action |
| --- | --- |
| Ctrl+O / Ctrl+Shift+O / Ctrl+S | Open CF32 / Compare / Save as TIFF |
| Ctrl+1 / Ctrl+2 / Ctrl+3 | Raw / Range Compress / Azimuth Compress |
| Ctrl+, / Ctrl+Shift+L | Processing settings / unload everything |
| 1–6 | Magnitude in dB, linear magnitude, wrapped phase, real, imaginary, multilook intensity |
| M / C | Measure / clear box |
| B | Toggle burst boundaries, labels, overlaps and padding |
| Z / F / F11 | Zoom box / fit selection / toggle full screen |
| T / D / W | Point target / Plot Doppler / Waterfall |
| Alt+click (Option+click on macOS) | Pin or release the crosshair |
| Escape | Unpin, clear the box and return to panning |

Hover over a sample to see its zero-based file row and column, segment, slant range, vertical coordinate, magnitude in dB, phase in radians, I/Q and fitted Doppler centroid where available. Compare links the cursor, display modes and tools across both panes. Readouts and analyses always use the original complex samples. Multilook averages power in nonoverlapping 4×4 blocks within each segment and displays the result in dB on the original grid. Display modes other than magnitude in dB use 32-bit magnitude TIFF export.

**Spectrum** opens a range, azimuth or 2D FFT of the measurement box, or the current view if there is no box. Center the selection on one segment. The viewer clips it to that segment and uses at most the central 2048 samples per dimension. Each transformed axis uses a Hann window normalized by its sum. The window title shows the actual rows and columns. Shift+drag to measure.

#### Point target inspector

On an azimuth-compressed image, press **T** and drag a small box around one isolated bright return. The box selects the brightest sample in the segment under its center. The inspector uses surrounding data outside the box, up to 40 samples per side. Keep the target at least 16 samples from segment edges. In Compare, A is the left file and B is the right file. Each file gets an independent peak search over the corresponding native pixels. Check the reported positions to confirm both peaks represent the same scatterer.

The inspector removes a local azimuth phase ramp estimated from adjacent lines, interpolates the complex response by 32× using periodic sinc interpolation, and plots cuts through the refined peak. The contour maps span ±6 samples. These are local estimates without an orbit-based TOPS deramp or clutter subtraction.

- **IRW** is the distance between interpolated half-power crossings. Range uses slant metres. For focused IW and stripmap data, the processor estimates `azimuth_spacing_m` per segment from mid-aperture ground speed at mid-range divided by the output line rate. The calculation tracks the zero-Doppler plane using Earth-fixed orbit velocities and a right-looking WGS84 footprint at zero terrain height. With only one orbit vector, it falls back to a circular-orbit approximation. The inspector automatically reports azimuth IRW in metres for each file. Adjust the spacing to override it, or set it to zero for milliseconds. Older sidecars without this field default to milliseconds. The azimuth plot retains its time axis.
- **PSLR** compares the strongest sidelobe power to peak power. **ISLR** compares integrated sidelobe power to mainlobe power. Both are one-dimensional ratios in dB over ±10 IRW.
- Dashed lines mark the first local minimum on each side between roughly 0.75 and 1.65 IRW from the peak. If a minimum is missing, the inspector uses the lowest value in that interval and flags the result. Nearby targets or clutter can bias both metrics.

#### Burst overlays

Toggle **Bursts** or press **B** in the main or comparison window. Cyan outlines show the valid extent of each burst or stripmap block. Amber marks intersecting extents, including swath overlaps. Pink marks padding outside the valid columns. Blank temporal gaps stay empty. The overlay uses the output grids in the JSON, so cropped input overlaps cannot be recovered. Use the segment selector to isolate a burst. Hover for the fitted Doppler centroid where available. The overlay does not affect analysis or TIFF export.

#### Waterfall

Choose **Waterfall** to view consecutive azimuth lines as one uninterrupted stream of complex samples. The display starts at the last clicked row or the first row in the current selection. Choose a swath if several are visible. Use **First row** or the slider to jump to a position, **Lines** to set the visible span, and **Play** to advance through the stream. Playback is for inspection, not real-time acquisition.

Frequency increases to the right in MHz. Time increases downwards in milliseconds, starting at zero for the selected stream. The viewer concatenates valid samples before taking overlapping Hann-windowed FFTs, skipping padding and elapsed time between lines and bursts. A window can span a join, so discontinuities there may appear as broadband energy. Use **FFT bins** to trade time resolution for frequency resolution, **Zoom Box** to inspect a region, and **Shift+drag** to measure duration and bandwidth.

Press **Space** to play or pause. Set the target speed from 1 to 32 rows per second or check **Reverse** to step toward earlier rows. A gold line on the source image tracks the first displayed row. **Row boundaries** marks the joins without adding gaps. **Mean power** averages linear power in each frequency bin across the displayed page. **Max hold** keeps the highest bin values across pages until you reset the peak, disable it, or change FFT size.

**Listen** pauses scrolling and previews up to three seconds of the visible in-phase samples in acquisition order, played at 48 kHz. This slows the signal into the audio band. It uses the built-in `afplay` on macOS and Qt Multimedia on other platforms.

Raw, range-compressed and azimuth-compressed images support this view. Only raw data represent the received samples. Range-Doppler rows are frequency bins, so the waterfall is disabled for those files.

#### Unloading and exporting swaths

**Clear** in the main toolbar closes analysis and comparison windows, unloads the swaths, and leaves the files on disk and processing preferences intact.

**Save as TIFF** exports the full resolution of each visible swath, independent of zoom. Selecting one segment exports its entire swath. Choose a filename for one swath or a destination folder for **All Swaths**. The viewer preserves the CF32 sample layout (including padding) and reverses row order so the first row appears at the bottom. It does not add display gaps, geographic coordinates, plot annotations, or complex phase data.

- **8-bit grayscale** maps the current histogram limits to black and white.
- **32-bit magnitude (dB)** saves floating-point values using the viewer's magnitude formula, independent of display contrast.

TIFF export uses `tifffile`, included in `environment.yml`. For an existing viewer environment, install it with `python -m pip install tifffile` if missing. Large exports use BigTIFF automatically. Canceling leaves the current destination untouched and keeps any previously completed swaths.

#### Processing settings

While processing, the status bar shows the current swath and one-based IW burst or stripmap block number. The progress bar counts completed units, then shows the percentage of CF32 rows written. Rebuild `s1_write` after updating the viewer to get these messages.

Open **Processing settings** before starting a job. Each checkbox enables its window and the adjacent field sets its coefficient. **Defaults** enables both windows and restores 0.65 in range, 0.80 in azimuth and 330 Hz. Settings stay in effect for the current viewer session, including all three jobs in **All Swaths**. Raw output ignores these settings. Range compression uses only the range window, and Doppler bandwidth applies only to focused IW products. Choose **Overwrite** to apply changes to an existing output.

#### Geocoding a focused image

Enable **Processing settings → Geocode after focusing** before **Azimuth Compress**
to open a north-up map as soon as the focused output loads. Alternatively, open
a focused CF32, select a burst, a swath or **All Swaths**, then click **Geocode**.
The selection controls coverage independently of the plot zoom. The source CF32
and its metadata are unchanged.

- **Focused map spacing** defaults to 90 m. At 10, 20 or 30 m the viewer prompts
  for a tiled GeoTIFF and streams it to disk. Check **Export power + RTC GeoTIFF**
  to use the same workflow at coarser spacings. The interactive map remains
  limited to 30 million cells. The streamed export bypasses this limit.
- The two bands are geocoded multilooked power and local projected-area terrain
  corrected power in dB (sigma nought and local gamma nought for calibrated data).
  Uncalibrated input remains on a relative scale. The local correction uses DEM
  slopes and the zero-Doppler look and velocity vectors. It masks locally
  back-facing and reversed slopes, without tracing distant shadows or resolving
  multiple surfaces in layover. Spacings are nominal at scene centre on WGS84.
  A 10 m grid still uses the available DEM and sensor resolution.
- The viewer tries validated ESA POEORB, then RESORB, then smoothed Level-0
  state vectors. It displays the orbit source on the map. Older sidecars without
  orbit vectors need to be regenerated. For untagged Sentinel-1 sidecars with
  uniform half-second timestamps at one-second cadence, the focused fallback
  applies the legacy +0.5 s POD timing correction and labels it in the window.
- The viewer downloads and caches a buffered Copernicus GLO-30 DEM converted to
  ellipsoidal heights, using the same dependencies as automatic InSAR downloads
  (`requests`, GDAL and `hyp3lib`). A DEM is required. Polar and antimeridian
  crossings are unsupported.
- **All layers GeoTIFF…** saves WGS84 longitude/latitude (EPSG:4326) bands for
  magnitude in dB, wrapped phase in radians and multilooked intensity in dB.
  The overview averages native power before mapping, using approximate map-sized
  blocks. The input radiometric scale is preserved.
- **Complex GeoTIFF…** writes complex float32 I/Q. Each geographic center maps
  to the nearest valid radar sample, preferring the range interior of overlapping
  swaths and the azimuth interior of overlapping bursts. Gaps are NaN. Map spacing
  controls sampling, so a coarse export omits native samples. Keep the original
  CF32 for interferometry.

#### Comparing files

Choose **Compare** and select either two CF32 files or one focused CF32 and one Sentinel-1 IW SLC measurement TIFF. Each CF32 needs its JSON. For a production comparison, choose the matching swath and polarization in `*.SAFE/measurement/`, for example `s1a-iw2-slc-vv-….tiff`. Keep the original XML under `*.SAFE/annotation/` or beside the TIFF with the same stem. The CF32 is always reference A when comparing with a TIFF. Use the measurement TIFF, not a rendered export or a GRD.

Automatic registration uses SciPy and tifffile, both in `environment.yml`. In an existing viewer environment install missing packages with `python -m pip install scipy tifffile`.

- For focused data from the same acquisition, the viewer pairs bursts by acquisition time, accounts for range and azimuth sampling, finds the coarse shift by matching image texture, and fits a separate affine transform to local matches in each pair. Sampling ratios up to 5:1 per axis are supported. The SLC reader expects uncompressed, contiguous complex strips and valid IW burst annotations.
- For repeat passes, leave **Auto-register focused CF32 pairs** enabled and choose two focused CF32 swaths with matching IW number and polarization. Reprocess older files to include orbit vectors in both JSON files. The viewer projects the reference grid onto the WGS84 ellipsoid, uses the secondary orbit to predict burst matches, then refines them with image texture and complex sublooks. Enhanced spectral diversity (ESD) uses adjacent burst overlaps to refine azimuth timing, including a range slope where supported. Hover over **Registered** to see timing corrections, skipped overlaps and interferometric phase steps before and after ESD on alternating strips withheld from the fit. These checks measure continuity across bursts. Terrain correction and absolute phase calibration are outside their scope.
- The viewer displays the common valid rectangle of each accepted pair. It skips unmatched or unreliable segments. Hover over **Registered** for the burst mapping, match counts and median fit residuals in reference pixels. These residuals describe the fit, not absolute geolocation accuracy. Registration can be canceled. Allow temporary disk space roughly equal to the reference CF32 size.
- B is resampled onto A's grid for image tools, profiles and difference maps. Hover over B for its native coordinates. The **Point target** tool maps the search box back to the original samples in each file and uses each file's native spacings for measurements and plots. No source files are changed.
- Already aligned focused pairs can use their original grids. Disable **File → Auto-register focused CF32 pairs** for direct index comparison of matching CF32 grids. Raw, range-compressed and range-Doppler comparisons require matching dimensions, sampling and segment layout.

Pan or zoom in either pane, or use the shared toolbar to change segments and tools. **A tools** and **B tools** open per-file analyses. TIFF export uses the original swath magnitude and is disabled for resampled B.

| Comparison | Controls and interpretation |
| --- | --- |
| Side by side | Adjust the histograms independently or enable **Link contrast** to share limits and color maps. |
| Blink | Press **Space** to alternate A and B at the same zoom. |
| Swipe | Drag the vertical divider between A on the left and B on the right. |
| A − B magnitude | Signed difference in dB. Positive values mean A is stronger. |
| A − B phase | Wrapped phase of `A × conj(B)` in radians. |
| Coherence | Magnitude of summed complex cross-products divided by the geometric mean of summed powers in a 7×7 neighborhood. Windows clip to valid segment bounds. Zero-energy windows display zero. |

Blink and Swipe enable linked contrast. For registered pairs, linked limits compensate for the difference in median brightness. The sample values and magnitude difference retain the original gain difference. Products may have different radiometric scales and phase conventions. Amplitude registration alone does not calibrate phase or remove TOPS phase ramps for interferometry. The maps use full-resolution samples, so large calculations show a cancelable progress dialog.

Click either image for both row analyses or **Shift+click** for both column analyses. The paired plots and spectrograms share horizontal zoom. Check **Overlay other file** to add dashed traces from the other file to the amplitude, power and phase plots. Hover over a filename to see its full path.

#### Interferograms and coherence

Open **Compare** with two registered repeat-pass IW CF32 files, then click **InSAR… → Generate maps**. Use the same swath and polarization and leave automatic registration enabled. Pan and zoom the linked phase and coherence plots together. The phase mask defaults to 0.30 and only changes the display.

Check **Auto orbits** before **Generate maps** to download a matched [ESA orbit pair](https://step.esa.int/auxdata/orbits/Sentinel-1/). The viewer prefers POEORB and tries RESORB if either precise file is unavailable or fails validation. The status line reports the orbit type used. If neither pair validates, choose local or onboard orbits. Automatic orbit downloads require `requests` and no credentials.

**Smoothed onboard** is the default. It fits cubic ECEF velocities, integrates them and anchors the result to the mean recorded position. This works offline. Choose **Precise POEORB pair…** or **Restituted RESORB pair…** to supply Earth-fixed Sentinel-1 orbit files. Select one EOF or single-EOF ZIP per acquisition in A then B order. Both files must match the selected type. [ESA restituted orbits](https://step.esa.int/auxdata/orbits/Sentinel-1/RESORB/) can be used while precise orbits are pending. Check coverage and satellite at the [ESA orbit archive](https://step.esa.int/auxdata/orbits/Sentinel-1/POEORB/). The reader checks timestamps and track agreement. The orbit choice affects phase prediction on the same registered data. It leaves focusing, registration and ESD unchanged.

The default removes the WGS84 ellipsoid contribution. **Local DEM…** requires an EPSG:4326 GeoTIFF containing heights above the WGS84 ellipsoid in meters, with coverage beyond the swath edges. **Download DEM…** uses [HyP3](https://github.com/ASFHyP3/hyp3-lib/blob/develop/src/hyp3lib/dem.py#L71) to prepare a buffered Copernicus GLO-30 GeoTIFF with geoid conversion. Reuse the saved TIFF offline. Install GDAL for local files and hyp3lib for downloads with `conda install -c conda-forge gdal` followed by `python -m pip install hyp3lib`. Downloads require internet access. Terrain intersection can fail in steep terrain. Invalid cells are masked.

The viewer subtracts the predicted phase from A times conjugate B before averaging in disjoint cells. Set **Azimuth looks** (default 5 lines) and **Range looks** (default 25 samples), then click **Generate maps**. Smaller cells preserve finer fringes. Larger cells suppress noise but can average across steep phase changes. At 1 × 1 the coherence magnitude is always one for nonzero samples. The viewer drops incomplete edge cells and reports cell centers. **Save NPZ…** exports the unmasked normalized complex cross-products by reference burst ID. The archive records `orbit_model`, `azimuth_looks` and `range_looks`. For burst 0, use `np.angle(data["complex_coherence_0"])` for wrapped radians and `np.abs(data["complex_coherence_0"])` for coherence. Coordinates are `time_s_0` and `slant_km_0`. Overlap samples are retained per burst. The output remains in radar coordinates and can include atmospheric delay and residual orbit errors.

For a repeatable orbit comparison, run the following command with matching files. Omit `--dem` for ellipsoid-only flattening. Replace `--poeorb` with `--resorb` to compare restituted orbits.

```sh
python compare_orbits.py --poeorb A.EOF B.EOF --dem terrain.tif \
  --pair A_IW1.cf32 B_IW1.cf32 --pair A_IW2.cf32 B_IW2.cf32 \
  --pair A_IW3.cf32 B_IW3.cf32 > orbit_comparison.csv
```

The CSV reports median coherence over common valid cells and the weighted circular mean phase difference (precise minus smooth) with its concentration for cells reaching 0.30 coherence in both results.

#### SNAPHU displacement maps

Install the [SNAPHU executable](https://web.stanford.edu/group/radar/softwareandlinks/sw/snaphu/) on the viewer's PATH. For example, use `brew install snaphu` on macOS. The wrapped maps remain available without SNAPHU.

**Workers** defaults to **Auto**. Large grids use up to eight SNAPHU processes on
overlapping tiles. The viewer rebuilds connected components across the assembled
phase and retries serially if the tiled command fails. Small grids stay serial.
Set **Workers** to **1** for single-tile processing, especially when checking
possible cycle slips near seams or low-coherence regions. Parallel and serial
solutions may differ. The setting also applies to automatic ERA5 unwrapping.

1. Generate registered repeat-pass maps with more than one look. The viewer joins bursts in radar coordinates, choosing the nearest cell and preferring the burst interior in overlaps. Gaps are masked.
2. Set the coherence threshold and select **Unwrap with SNAPHU**. This runs deformation mode with the product of the two look counts as a nominal looks estimate. Correlated samples can reduce the effective number of independent looks. Changing the mask requires another run.
3. Inspect **Components** and **Unwrapped phase**. Label zero is excluded from LOS. Different components may have unrelated integer-cycle offsets. A small mean seam step can hide localized errors, particularly near faults.
4. **LOS displacement** shows meters relative to the median of the largest component. Click a reliable pixel in the left plot to set zero and display its component. Choose **Use component median** to restore the default. Positive is toward the satellite for A times conjugate B. The conversion is −λΔφ/(4π). This includes atmospheric and residual orbit contributions.
5. **Save NPZ…** includes the wrapped bursts plus `mosaic_time_s`, `mosaic_slant_km`, `unwrapped_rad`, `component_id`, `los_toward_m`, `radar_frequency_hz`, `unwrap_threshold` and `reference_rc`. The reference is a zero-based mosaic row and column, or (−1, −1) for the default.

When a single timing offset and range slope cannot describe the overlap phase, ESD tests a denser local fit using circular averaging. It tapers corrections near half-cycle ambiguity and suppresses unsupported regions. Alternating strips are reserved for checking the fit.

#### Geocoding InSAR maps

In **Compare → InSAR**, generate the maps, optionally unwrap and set a LOS reference, then choose **Map spacing** and click **Geocode…**. A north-up window opens with longitude, latitude and a hover readout. Select a layer or use **Export all bands as GeoTIFF…**. The window captures the current results. Geocode again after changing the reference or unwrapping.

The viewer uses the reference orbit selected for map generation and the same ellipsoid or DEM. At each geographic pixel center it solves for zero-Doppler time and slant range and samples the nearest mosaic cell. This avoids interpolating across phase wraps and component boundaries. WGS84 longitude and latitude are in degrees (EPSG:4326). Spacing is nominal at the swath center, with a 90 m default. Finer spacing increases file size without increasing the native resolution. Polar and antimeridian-crossing grids are unsupported.

The float32 GeoTIFF requires GDAL. Bands are coherence and wrapped phase (radians), followed after SNAPHU by unwrapped phase (radians), component ID and LOS displacement (meters, positive toward the satellite). NaN marks no data. The wrapped band preserves the samples before display masking. The LOS reference is unchanged and only its connected component has displacement. DEM correction does not resolve radar layover or shadow.

#### Optional ERA5 tropospheric correction

Check **ERA5 correction** before **Generate maps**. The viewer selects **Automatic DEM** when starting from the ellipsoid, downloads the terrain, runs SNAPHU, and opens **ERA5 LOS**. You can also select a local DEM. Choosing the ellipsoid turns correction off. Automatic orbit selection is independent.

Automatic correction uses final hourly [ARCO ERA5](https://github.com/google-research/arco-era5) fields and EGM2008. Install SNAPHU, GDAL with Zarr and Blosc support, `requests` and `hyp3lib`. No CDS login is needed. Budget about 1 GB of weather downloads for a new pair plus the DEM. Global weather chunks are temporary. Regional fields, prepared delays, automatic DEMs and orbit files are reused in the system cache under `sentinel1_decode` (on macOS, `~/Library/Caches/sentinel1_decode`). If final data is unavailable for a recent pass, the uncorrected maps remain accessible. Automatic preparation excludes antimeridian crossings.

For manual processing of a CF32 pair with a DEM, prepare a delay file in the same A/B order as Compare.
Use a regional [ERA5 pressure-level NetCDF](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-pressure-levels)
with all 37 levels and the UTC hours bracketing both acquisition midpoints. Include temperature
(`t`, K), specific humidity (`q`, kg/kg) and geopotential (`z`, m²/s²). Provide a north-up
EGM2008 geoid separation GeoTIFF in meters with WGS84 longitude and latitude. Both grids
must extend beyond the entire radar mosaic. Preparation requires xarray and a NetCDF reader.

```sh
python viewer_era5.py reference.cf32 secondary.cf32 weather.nc geoid.tif pair_era5.npz
```

After **Unwrap with SNAPHU**, click **Load ERA5…** and select the prepared file.
Switch between **LOS displacement** and **ERA5 LOS**. Click a reliable pixel to give
both layers the same zero point. Otherwise each uses its own largest-component median.
The viewer interpolates hydrostatic and wet delays to the scene times and terrain heights,
projects along the local radar look direction using a secant approximation, and adds the
secondary minus reference path delay to positive-toward LOS. The height grid spans
−500 to 9000 m above the geoid. Unwrapped phase and coherence remain unchanged.
GeoTIFF includes the total differential delay and corrected LOS. Radar NPZ also
separates wet and hydrostatic terms. ERA5 can miss localized atmospheric changes.

#### GNSS validation

After unwrapping, click **Geocode…**, open **GNSS validation**, zoom to the area of interest
and click **Fetch visible stations**. The viewer uses the [Nevada Geodetic Laboratory](https://geodesy.unr.edu/)
station catalog and IGS20 daily positions. Downloads use `requests` and stay fresh in the local
cache for 24 hours. Hover over markers for residuals or click one to select its table row.
Switch between LOS layers to change the marker colors. **Save CSV…** includes station coordinates,
source URLs, sampling settings, time windows, east/north/up changes and LOS results in meters.

- Each UTC acquisition date uses three days before through two days after. For pairs less than
  six days apart the windows shrink to avoid overlap. At least three separate daily positions
  per window and a consistent antenna height and longitude reference are required.
- The viewer projects the difference in median positions toward the reference satellite at each site.
  It compares this with the median of at least five distinct valid radar cells on the geocoded map
  within 300 m at coherence ≥ 0.40 by default. Adjust the radius or threshold and fetch again
  to resample. Coarse map spacing can leave too few cells.
- By default each station uses the median InSAR minus GNSS offset of all other included stations
  to set its datum. For a fixed independent check, set some roles to **Reference** and leave
  the validation sites as **Test**. **Exclude** removes a station from both calculations.
  Each LOS layer gets its own offset. Only test sites contribute to RMSE. These adjustments
  affect the comparison table only. The source maps and GeoTIFF retain their original datum.
- Daily GNSS medians can include motion outside the radar acquisition interval. Local deformation,
  station changes and low coherence can also affect residuals. Credit NGL and the original
  station data providers when using the measurements.

#### Optional combined ERA5 and GNSS delay correction

1. Apply ERA5 and open **Geocode… → GNSS validation → Fetch visible stations**.
2. Assign **Fit** to at least three receivers with good spatial coverage. Keep separate
   **Reference** stations for datum alignment and **Test** stations for scoring.
3. Click **Apply ERA5 + GNSS**. The viewer downloads five-minute NGL IGS20
   troposphere solutions for Fit sites, caches the daily records and opens the combined
   LOS layer. Each receiver needs bracketing measurements at both acquisition times.
4. Compare **ERA5** and **Both** in the table. Hover over a marker for its distance
   from the nearest usable fit station. Triangles show the selected fit sites.
   **Save CSV…** includes the fitted zenith residuals and **Export all bands as GeoTIFF…**
   includes the slant adjustment and combined LOS. The correction belongs to this map
   window. The original radar NPZ stays unchanged.

For each fit station the viewer subtracts the ERA5 zenith delay change at station
height from the observed zenith total delay change (B minus A). A Gaussian kernel
with 25 km length scale and 0.25 diagonal regularization interpolates the residuals.
The adjustment tends to zero far from receivers. The viewer projects the adjustment
along the local radar look direction and restores the selected LOS datum. Fit sites
are excluded from datum alignment and RMSE. Changing fit membership or fetching
stations again clears the combined result. Nearby weather can vary faster than the
station spacing allows the model to resolve. Check independent test sites before
adopting the combined layer.

#### Doppler centroid

For IW azimuth-compressed data, select **Plot Doppler** to compare the fitted Doppler centroid in Hz against slant range in km. The plot uses the swaths or segments selected in the main window. Click a curve or select a burst from the list to see its coefficients. Select **All bursts** to compare the curves again. If an older JSON file lacks the fit, run **Azimuth Compress** and choose **Overwrite** to generate it.

Each fitted segment stores a `doppler_centroid` object with `coefficients` in ascending order, `reference_time_s` and `end_time_s`. For a two-way slant range delay τ, let t = τ − reference_time_s in seconds. The centroid in Hz is c₀ + c₁t + c₂t². The viewer uses the same inclusive delay interval as the decoder.

Selecting one burst also shows the fine Doppler estimates. Hover over a point for its coherence, residual (measured minus fitted frequency), and fit weight. Orange marks points downweighted by the robust fit or assigned zero weight. The residual RMS describes scatter around this fit, not absolute accuracy. Older polynomial-only files still display the fitted curve.

The `doppler_centroid` JSON object includes `steering_offset_hz` and `fine_estimates`. Each point records `slant_range_time_s`, `frequency_hz`, `coherence`, `residual_hz`, and `weight`. The estimator averages power-normalized pulse-pair correlations within range blocks, then fits a quadratic with squared coherence and Huber weights. It assumes the mean Doppler is on the PRF branch nearest zero. A partial burst receives a steering correction when its beam addresses match the beginning or end of a longer sweep in the same swath. An isolated partial sweep has no such reference.

In C++, `s1.get_doppler_polynomial(burst)` returns an optional `DopplerPolynomial` for the original zero-based burst index of the last processed product. Skipped bursts and products without a fit return `std::nullopt`.

#### Writing metadata from C++

Call the matching writer before processing another product on the same decoder.

```cpp
S1_Decoder s1(in_filename);
auto data = s1.get_azimuth_compressed_swath(swath_name);
s1.write_azimuth_compression_metadata(metadata_filename);
```

| Processing level | Decoder method |
|---|---|
| `raw` | `write_raw_metadata` |
| `range_compressed` | `write_range_compression_metadata` |
| `range_doppler` | `write_range_doppler_metadata` |
| `azimuth_compressed` | `write_azimuth_compression_metadata` |

#### Image Formation Examples
The sample image *data/points/point.dat* is the VV data from [S1A_IW_RAW__0SDV_20240813T095440_20240813T095513_055193_06BA22_1119-RAW](https://search.asf.alaska.edu/#/?searchType=List%20Search&searchList=S1D_IW_RAW__0SDV_20261213T014946_20261213T015018_005880_00B577_9EDB-RAW&resultsLoaded=true&granule=S1D_IW_RAW__0SDV_20261213T014946_20261213T015018_005880_00B577_9EDB-RAW).

```bash
$ bin/s1_write swath IW2 data/palmdale/palmdale_vv.dat IW2.tif --norm
```
![swath_write_example](imgs/palmdale_raw.png)

```bash
$ bin/s1_write range_compressed_swath IW2 data/palmdale/palmdale_vv.dat RC_IW2.tif --norm
```
![swath_rc_write_example](imgs/palmdale_range_compressed.png)

```bash
$ bin/s1_write azimuth_compressed_swath IW2 data/palmdale/palmdale_vv.dat AZ_IW2.tif --norm
```
![swath_az_write_example](imgs/palmdale_azimuth_compressed.png)
![swath_az_write_example](imgs/palmdale_corner_reflectors.png)

Some basic heuristic RFI mitigation is also available. I'm currently working on a better version that should work without as much guess work. The values in the commands below are probably good starting points for VV and VH, respectively.

```bash
$ bin/s1_write azimuth_compressed_swath_eccm IW2 13000 100 data/korea_patriot/korea_patriot_vh.dat data/korea_patriot_vh_iw2_eccm.tif --norm
```
Without ECCM               |  With ECCM
:-------------------------:|:-------------------------:
![swath_az_write_example](imgs/korea_interference.png)   |  ![swath_az_write_example](imgs/korea_mitigated.png)

```bash
$ bin/s1_write azimuth_compressed_swath_eccm IW2 15000 250 data/petro_interference/petro_interference_vv.dat data/petro_interference_vv_iw2.tif --norm
```
Without ECCM               |  With ECCM
:-------------------------:|:-------------------------:
![swath_az_write_example](imgs/rostov_interference.png)   |  ![swath_az_write_example](imgs/rostov_mitigated.png)

#### Packet Information

```bash
$ bin/s1_print --help
packet_info [packet_index] [path]
complex_samples [packet_index] [path]
swath_names [path]
index_records [path]
annotation_record [record_index] [path]
state_vectors [path]
```

#### Examples

The sample image *data/sample/sample.dat* is the VV data from [S1A_IW_RAW__0SDV_20240806T135224_20240806T135256_055093_06B68A_AE41](https://search.asf.alaska.edu/#/?searchType=List%20Search&searchList=S1A_IW_RAW__0SDV_20240806T135224_20240806T135256_055093_06B68A_AE41&resultsLoaded=true&granule=S1A_IW_RAW__0SDV_20240806T135224_20240806T135256_055093_06B68A_AE41-RAW)
```bash
$ bin/s1_print print_packet_info 0 data/sample/sample.dat
Primary Header:
packet_version_number: 0
packet_type: 0
secondary_header_flag: 1
process_id: 65
process_category: 12
sequence_flags: 3
packet_sequence_count: 11157
packet_data_length: 18621

Secondary Header:
coarse_time: 1406987562
fine_time: 7757
sync_marker: 892270675
data_take_id: 225252800
ecc_number: 8
test_mode: 0
rx_channel_id: 0
instrument_configuration_id: 7
sc_data_word_index: 27
sc_data_word: 48835
space_packet_count: 240533
pri_count: 243384
error_flag: 0
baq_mode: 12
baq_block_length: 31
range_decimation: 8
rx_gain: 8
tx_ramp_rate_sign: 1
tx_ramp_rate_mag: 1605
pulse_start_frequency_sign: 0
pulse_start_frequency_mag: 12335
pulse_length: 1967
rank: 9
pri: 21859
swst: 3681
swl: 13979
ssb_flag: 0
polarisation: 7
temperature_compensation: 3
elevation_beam_address: 6
azimuth_beam_address: 385
calibration_mode: 0
tx_pulse_number: 6
signal_type: 0
swap: 1
swath_number: 10
num_quadratures: 11938

Operating Mode Info:
Data Format: D
BAQ Mode: fdbaq_mode_0
BAQ Block Length: 256
Test Mode: measurement_mode
Sensor Mode: interferomatric_wide_swath
Signal Type: echo
Error Status: nominal

Pulse Info:
Swath: IW1
RX Polarization: V
TX Polarization: V
Pulse Length: 52.4048
TX Ramp Rate (TXPRR): 1.07823
Start Frequency (TXPSF): -28.2515
PRI: 582.367
SWL: 372.428
SWST: 98.0692
RX Gain: -4
Range Decimation: 8
TX Pulse Number: 6
```

```bash
$ bin/s1_print swath_names data/sm_sample/sample.dat
S1_100MHz_TXCAL: 80
S1_TXCAL: 250
S1_100MHz_CAL: 20
S1: 60701
```

```bash
$ bin/s1_print state_vectors data/sample/sample.dat
```
![state_vectors_example](imgs/state_vectors.png)

```bash
$ bin/s1_print print_complex_samples 0 data/sample/sample.dat
# 50,000 lines later...
...
(-11.201,1.59988)
(1.59988,8.00034)
(-4.80058,-11.201)
(-4.80058,20.8031)
(4.80058,4.80058)
(17.6024,17.6024)
(4.80058,31.7194)
(-14.4017,8.00034)
(-11.201,20.8031)
(-4.80058,1.59988)
(1.59988,-4.80058)
(-8.00034,-4.80058)
(-4.80058,-14.4017)
(1.59988,11.201)
(1.59988,-4.80058)
```

## Compiling

Run the commands below from the project root, where `CMakeLists.txt` lives. Windows support is still experimental.

### Requirements

- CMake 3.20 or newer and a build tool such as Make, Ninja, or MSBuild
- A C++23 compiler and standard library
- [OpenMP](https://www.openmp.org/) support for C++, including the headers and runtime
- [FFTW3](https://www.fftw.org/) (double precision) and [libtiff](https://libtiff.gitlab.io/libtiff/), including development headers
- [JSON for Modern C++](https://github.com/nlohmann/json) with its CMake package (`nlohmann_json`)

CMake can use `pkg-config` to locate FFTW3 if available. Python and the GUI packages are only needed for `viewer.py`.

If you use Conda, the included [environment.yml](environment.yml) lists the build tools, libraries, and viewer dependencies. Create the environment once and activate it before configuring the build.

```bash
conda env create -f environment.yml
conda activate sentinel1_decode
```

### Build and verify

```bash
cmake -S . -B build
cmake --build build --config Release --parallel
```

CMake creates `build/` for intermediate files and places both executables directly in the project's **`bin/`** directory. No install step is needed. Check that both programs start and print their available commands.

```bash
./bin/s1_print --help
./bin/s1_write --help
```

On Windows, use `.\bin\s1_print.exe` and `.\bin\s1_write.exe` in PowerShell.

For a debug build, add `-DCMAKE_BUILD_TYPE=Debug` to the configure command and replace `--config Release` with `--config Debug` in the build command. All configurations share the same executable paths, so a debug build can overwrite the release binaries.

Run `python -B -m unittest discover -s tests` after building to check CF32 exports and metadata using synthetic packets.

### Troubleshooting

- **Missing dependencies** — Check that the development headers and libraries are installed. For a custom installation, add `-DCMAKE_PREFIX_PATH="/path/to/prefix"` to the configure command. Use the directory containing `include/` and `lib/`.
- **OpenMP missing with Apple Clang** — If you use Homebrew, run `brew install libomp` and configure again. CMake checks Homebrew for the installation path.
- **Changed compiler or Conda environment** — CMake caches toolchain settings. Use a fresh build directory by replacing `build` with `build-new` after both `-B` and `--build`.
