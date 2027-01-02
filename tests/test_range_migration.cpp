#include "image_formation.h"
#include <stdexcept>

namespace {
void check(bool ok, const char* message)
{
    if (!ok) throw std::runtime_error(message);
}
}

int main()
{
    auto telemetry = SUB_COMM_KEY_VAL_F;
    telemetry["pod_data_stamp"] = 1245721813.0;
    telemetry["data_time_stamp"] = parse_time_stamp((1245721812ULL << 24) | 0xe00000);
    telemetry["q0_quaternion"] = 1;
    check(telemetry["data_time_stamp"] == 1245721812.875, "GPS fractional timestamp");
    check(STATE_VECTOR(telemetry).time == 1245721813.0, "Orbit must use POD time");

    // Equatorial zero-Doppler plane with X=0 and a northbound orbit.
    // The right-looking footprint is on the negative X side.
    STATE_VECTOR state;
    const double radius = SEMI_MAJOR + 700000;
    state.position = {0, radius, 0};
    state.velocity = {0, 0, 7500};
    STATE_VECTORS orbit;
    orbit.times = {-1, 0, 1};
    orbit.velocities = {{-1, 7, 7500}, {0, 0, 7500}, {1, -9, 7500}};
    const D_VEC_1D distances = {800000, 950000};
    const auto effective = get_effective_velocities(orbit, state, 0, distances);
    const auto circular = get_effective_velocities(STATE_VECTORS{}, state, 0, distances);
    for (size_t j = 0; j < distances.size(); ++j)
    {
        const double r = distances[j];
        const double down = (radius*radius + r*r - SEMI_MAJOR*SEMI_MAJOR)/(2*radius);
        const double across = std::sqrt(r*r - down*down);
        const double expected = std::sqrt(7500.0*7500 + across - 8*down);
        check(std::abs(effective[j] - expected) < 1e-8, "Incorrect orbit curvature or look direction");
        check(std::abs(circular[j] - 7500*std::sqrt(1-down/radius)) < 1e-8,
              "Incorrect circular fallback");
    }

    constexpr int n = 128;
    const auto bins = fftfreq(n, 1.0 / 64e6);
    D_VEC_1D ranges(n), speeds(n, 7100);
    for (int i = 0; i < n; ++i) ranges[i] = 830000 + 2.5 * i;
    CF_VEC_1D line(n, {1, -1});
    const auto original = line;
    auto factors = apply_secondary_range_compression(line, speeds, ranges, bins, 0);
    apply_range_cell_migration_correction(line, ranges, 2.5, factors);
    check(line == original, "Zero Doppler must be an identity");

    // Compare the SRC phase to the exact hyperbolic spectrum after removing
    // the constant and linear terms. Rationalization avoids cancellation.
    constexpr double fa = 3000;
    const double k = SPEED_OF_LIGHT * fa / (2 * speeds[n/2]);
    const double d = std::sqrt(1 - std::pow(k / CENTER_FREQ, 2));
    factors = apply_secondary_range_compression(line, speeds, ranges, bins, fa);
    check(std::abs(factors[0] - d) < 1e-14, "Incorrect migration factor");
    check(line[0] == original[0] && line[1] == line[n-1], "Incorrect FFT ordering");
    for (int i = 0; i < n; ++i)
    {
        const double f = bins[i];
        const double root = std::sqrt(std::pow(CENTER_FREQ + f, 2) - k*k);
        const double excess = -std::pow(f*k / (CENTER_FREQ*d), 2) / (root + CENTER_FREQ*d + f/d);
        const double phase = -4 * PI * ranges[n/2] * excess / SPEED_OF_LIGHT;
        check(std::abs(line[i] * std::polar(1., phase) - original[i]) < 0.005,
              "SRC did not cancel the secondary range phase");
    }

    // A fractional advance must preserve complex phase and follow the local delay.
    for (int i = 0; i < n; ++i)
    {
        line[i] = std::polar(1., 0.4 * i);
        const double shift = i < n/2 ? 2.25 : 4.5;
        factors[i] = ranges[i] / (ranges[i] + 2.5 * shift);
    }
    apply_range_cell_migration_correction(line, ranges, 2.5, factors);
    for (int i : {20, 90})
        check(std::abs(line[i] - std::polar(1., 0.4 * (i + (i < n/2 ? 2.25 : 4.5)))) < 0.001,
              "Incorrect fractional range migration");

    line.assign(n, {});
    line[0] = line[40] = 1;
    for (int i = 0; i < n; ++i) factors[i] = ranges[i] / (ranges[i] + 7.5);
    apply_range_cell_migration_correction(line, ranges, 2.5, factors);
    check(line[37] == cdouble(1) && line[n-3] == cdouble{}, "Migration direction or edge wrap");
}
