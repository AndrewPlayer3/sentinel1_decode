#pragma once

#include <filesystem>
#include <format>
#include <regex>
#include "tiff.h"
#include "tiffio.h"
#include "signal_processing.h"
#include "image_formation.h"
#include "packet.h"
#include "state_vectors.h"
#include "s1_decoder.h"

void _write_tif(
    std::vector<double>& img_data,
    const int& rows,
    const int& cols,
    const std::string out_filename
);

void write_tif(
    CF_VEC_2D& img_data,
    const std::string& out_filename,
    const std::string& scaling_mode
);

void write_spectrogram(
    const std::string& in_filename,
    const std::string& out_filename,
    const std::string& swath_name,
    const int&         burst_num,
    const int&         azimuth_line,
    const std::string& scaling_mode
);

void write_burst(
    const std::string& in_filename,
    const std::string& out_filename,
    const std::string& swath_name,
    const int&         burst_num,
    const std::string& scaling_mode
);

void write_swath(
    const std::string& in_filename,
    const std::string& out_filename,
    const std::string& swath_name,
    const std::string& scaling_mode
);

void write_burst_replica_chirps(
    const std::string& in_filename,
    const std::string& out_filename,
    const std::string& swath_name,
    const int&         burst_num,
    const std::string& scaling_mode
);

void write_swath_replica_chirps(
    const std::string& in_filename,
    const std::string& out_filename,
    const std::string& swath_name,
    const std::string& scaling_mode
);

void write_range_compressed_swath(
    const std::string& in_filename,
    const std::string& out_filename,
    const std::string& swath_name,
    const std::string& scaling_mode,
    const ProcessingOptions& processing = {}
);

void write_range_compressed_burst(
    const std::string& in_filename,
    const std::string& out_filename,
    const std::string& swath_name,
    const int&         burst_num,
    const std::string& scaling_mode,
    const ProcessingOptions& processing = {}
);

void write_range_doppler_swath(
    const std::string& in_filename,
    const std::string& out_filename,
    const std::string& swath_name,
    const std::string& scaling_mode,
    const ProcessingOptions& processing = {}
);

void write_range_doppler_burst(
    const std::string& in_filename,
    const std::string& out_filename,
    const std::string& swath_name,
    const int&         burst_num,
    const std::string& scaling_mode,
    const ProcessingOptions& processing = {}
);

void write_azimuth_compressed_burst(
    const std::string& in_filename,
    const std::string& out_filename,
    const std::string& swath_name,
    const int&         burst_num,
    const std::string& scaling_mode,
    const ProcessingOptions& processing = {}
);

void write_azimuth_compressed_swath(
    const std::string& in_filename,
    const std::string& out_filename,
    const std::string& swath_name,
    const std::string& scaling_mode,
    const ProcessingOptions& processing = {}
);

void write_azimuth_compressed_burst_eccm(
    const std::string& in_filename,
    const std::string& out_filename,
    const std::string& swath_name,
    const int&         burst_num,
    const int&         detection_threshold,
    const int&         mitigation_threshold,
    const std::string& scaling_mode,
    const ProcessingOptions& processing = {}
);

void write_azimuth_compressed_swath_eccm(
    const std::string& in_filename,
    const std::string& out_filename,
    const std::string& swath_name,
    const int&         detection_threshold,
    const int&         mitigation_threshold,
    const std::string& scaling_mode,
    const ProcessingOptions& processing = {}
);
