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

// f_DC in Hz = c0 + c1*t + c2*t², t in seconds from the near-range delay.
struct DopplerPolynomial
{
    std::array<double, 3> coefficients;
    double reference_time_s;
    double end_time_s;
};

D_VEC_1D get_doppler_centroid(
    CF_VEC_2D& range_compressed,
    const double& doppler_centroid_rate,
    const double& burst_duration,
    L0Packet& first_packet,
    const int& num_rng_blocks = 15,
    DopplerPolynomial* polynomial = nullptr
);

double get_doppler_centroid_rate(
    PACKET_VEC_1D& burst_packets,
    const double& velocity
);

CF_VEC_2D dce_preconditioning(
    CF_VEC_2D& range_compressed,
    const double& doppler_centroid_rate,
    const double& burst_duration
);