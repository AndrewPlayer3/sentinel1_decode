#pragma once

#include <math.h>
#include <algorithm>
#include <numeric>
#include <execution>
#include <ctime>

#include "signal_processing.h"
#include "aux_decoding.h"
#include "packet.h"
#include "state_vectors.h"

const double BURST_CYCLE_TIME = 2.758273;
const double DESIRED_OVERLAP = 0.05; // seconds
const double TARGET_DURATION = BURST_CYCLE_TIME + DESIRED_OVERLAP;

CF_VEC_1D pulse_compression(
    const CF_VEC_1D& signal,
    const CF_VEC_1D& reference
);

CF_VEC_1D get_reference_function(
    const CF_VEC_1D& replica_chirp
);

std::pair<PACKET_VEC_2D, int> get_azimuth_blocks(
    PACKET_VEC_1D& packets
);

struct FrequencyUFRResult
{
    CF_VEC_2D data;
    D_VEC_1D frequencies;
    double df;
};

FrequencyUFRResult azimuth_frequency_ufr(
    CF_VEC_2D& data, const D_VEC_1D& dc, const D_VEC_1D& ka,
    double dc_rate, double prf, double bd);

struct FocusedTimeGrid
{
    double sampling_rate_hz;
    double start_from_center_s;
};

CF_VEC_2D azimuth_time_ufr(
    const CF_VEC_2D& data, const D_VEC_1D& dc, const D_VEC_1D& ka,
    double dc_rate, double prf, double bd, double df, FocusedTimeGrid* grid = nullptr,
    double alpha = DEFAULT_AZIMUTH_ALPHA);

D_VEC_1D get_effective_velocities(
    const STATE_VECTORS& orbit, const STATE_VECTOR& state, double time,
    const D_VEC_1D& slant_ranges);

D_VEC_1D apply_secondary_range_compression(
    CF_VEC_1D& range_line,
    const D_VEC_1D& effective_velocities,
    const D_VEC_1D& slant_ranges,
    const D_VEC_1D& range_freqs,
    double az_freq
);

void apply_range_cell_migration_correction(
    CF_VEC_1D& range_line,
    const D_VEC_1D& slant_ranges,
    double range_spacing,
    const D_VEC_1D& rcmc_factors
);
