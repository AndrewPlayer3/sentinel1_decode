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
#### CF32 metadata

Both CF32 commands automatically write a JSON file with the same base name as the binary output. For example, if the output has 1,000 rows and 128 columns, the first command below produces `burst_1000_128.cf32` and `burst_1000_128.json`.

```bash
bin/s1_write save_burst_as_cf32 IW2 0 raw input.dat burst.cf32
bin/s1_write save_swath_as_cf32 IW2 azimuth_compressed input.dat focused.cf32
```

The CF32 file contains row-major complex samples (real and imaginary float32 pairs) without a header. The viewer requires the matching JSON file in the same directory, including when opening a newly processed file. Schema version 1 records the source filename, swath, processing level, radar frequency, output dimensions and a `segments` array. Each segment describes one output burst or stripmap block. Use its own sampling rates and offsets when plotting across burst boundaries.

- `source_index` identifies the original zero-based burst or block. `row_offset` and `rows` locate it in the output.
- `starting_slant_range_m` is the nominal slant range at column zero. Add the column index times `range_spacing_m` to get the range in metres. Only `valid_cols` columns starting at `first_valid_col` contain data.
- `input_prf_hz` describes acquisition. For time-domain products, use `azimuth_sampling_rate_hz` for the output rows. Focused TOPS segments also give `azimuth_start_offset_s` relative to the first input pulse. The first packet's coarse and fine time fields are raw header values.
- For `range_doppler`, use `first_doppler_bin_hz` and `doppler_bin_spacing_hz` with the row index relative to the segment start.

Run `python viewer.py` to open a CF32 pair or process a DAT file. The main image shows slant range in kilometres and elapsed azimuth time increasing upward from zero at the first output sample. Gaps between bursts are left blank. Use the segment selector to isolate one burst or stripmap block. Range-Doppler products display one segment at a time with a Doppler frequency axis in Hz.

**All Swaths** is the default for Raw, Range Compress and Azimuth Compress. Select an IW DAT file, then create or choose a folder in the folder picker. The viewer processes IW1, IW2 and IW3 in sequence and saves one CF32/JSON pair per swath, such as `scene_IW2_raw_18547_24168.cf32` and `scene_IW2_raw_18547_24168.json`. Choose **Open Existing** for any matching swath you want to reuse. To process stripmap data, choose the individual stripmap swath instead.

The combined view uses the earliest output sample across all swaths as time zero and labels each swath above its slant range. Column analysis retains the original time reference relative to the earliest input pulse. Use the selector to show one swath or segment, including areas covered by another swath in the combined view.

Each selection opens a separate analysis window with the spectrogram below the amplitude, power, wrapped phase and unwrapped phase plots.

- **Left-click** a row for fast time in µs from its first valid sample and range frequency in MHz.
- **Shift+click** a column for azimuth time in seconds and Doppler frequency in Hz within the clicked segment. For range-Doppler products the corresponding axes are Doppler frequency in Hz and delay in seconds.
- On the image, spectrogram, or pop-up plots, **Shift+drag** or enable **Measure** and drag a box. On a row spectrogram, enclose a chirp to read its duration (ΔX in µs) and bandwidth (ΔY in MHz). **Clear** removes the box.
- In a pop-up, enable **Zoom Box** and drag over a region to fill that plot. All five plots follow the selected horizontal range. Only the selected plot changes its vertical range. **Reset Zoom** restores the full view. Toggle the active tool off to pan again.

#### Doppler centroid

For IW azimuth-compressed data, select **Plot Doppler** to compare the fitted Doppler centroid in Hz against slant range in km. The plot uses the swaths or segments selected in the main window. Click a curve or select a burst from the list to see its coefficients. Select **All bursts** to compare the curves again. If an older JSON file lacks the fit, run **Azimuth Compress** and choose **Overwrite** to generate it.

Each fitted segment stores a `doppler_centroid` object with `coefficients` in ascending order, `reference_time_s` and `end_time_s`. For a two-way slant range delay τ, let t = τ − reference_time_s in seconds. The centroid in Hz is c₀ + c₁t + c₂t². The viewer uses the same inclusive delay interval as the decoder.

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
