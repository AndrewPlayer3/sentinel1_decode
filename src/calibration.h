#pragma once

#include "packet.h"

struct CalibrationSequence {
    int first_pri;
    double peak_samples;
    double delay_s;
    double peak_to_rms_db;
    CF_VEC_1D replica; // Band-limited time-domain response, in packet coordinates.
};

struct InstrumentCalibration {
    std::string status = "unavailable";
    std::string method;
    int packet_count = 0;
    int rejected_sequences = 0;
    double sampling_rate_hz = 0;
    std::vector<CalibrationSequence> sequences;
    double delay_s = 0;
    double stddev_s = 0;
};

InstrumentCalibration estimate_calibration(const PACKET_VEC_1D& packets);
