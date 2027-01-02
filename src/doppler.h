#pragma once

#include <array>
#include <numeric>
#include <set>

#include "packet.h"
#include "signal_processing.h"
#include "image_formation.h"
#include "misc_types.h"
#include "state_vectors.h"
#include "structs.h"

struct DopplerEstimate
{
    double time_s, frequency_hz, coherence, residual_hz, weight;
};

// f_DC in Hz = c0 + c1*t + c2*t², t in seconds from the near-range delay.
struct DopplerPolynomial
{
    std::array<double, 3> coefficients;
    double reference_time_s;
    double end_time_s;
    double steering_offset_hz = 0;
    std::vector<DopplerEstimate> estimates;
};

D_VEC_1D get_doppler_centroid(
    CF_VEC_2D& range_compressed,
    const double& doppler_centroid_rate,
    double steering_offset_hz,
    L0Packet& first_packet,
    const int& num_rng_blocks = 15,
    DopplerPolynomial* polynomial = nullptr
);

double get_doppler_centroid_rate(
    PACKET_VEC_1D& burst_packets,
    const double& velocity
);

// Frequency correction at the observed midpoint relative to a full steering sweep.
double steering_offset_hz(const PACKET_VEC_1D& packets, const PACKET_VEC_2D& bursts,
                          double dc_rate, double prf);
