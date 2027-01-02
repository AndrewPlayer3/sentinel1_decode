#include "image_formation.h"

// Oversample the response of the deramped TOPS filter to a centered impulse.
int main()
{
    constexpr double bandwidth = 330;
    CF_VEC_2D data(32768, CF_VEC_1D(1));
    data[0][0] = 1;
    FocusedTimeGrid grid{};
    auto y = azimuth_time_ufr(data, {0}, {-2000}, -7000, 4096, bandwidth, 0.25, &grid, 0.5);
    const double peak = std::abs(y[y.size()/2][0]);
    double sidelobe = 0;
    int half_power = 0;
    for (size_t i = 0; i < y.size(); ++i)
    {
        const double t = grid.start_from_center_s + i / grid.sampling_rate_hz;
        const double amplitude = std::abs(y[i][0]) / peak;
        if (std::abs(t) >= 2 / bandwidth) sidelobe = std::max(sidelobe, amplitude);
        if (amplitude >= std::sqrt(0.5)) ++half_power;
    }
    const double width = half_power / grid.sampling_rate_hz;
    const double psl = 20 * std::log10(sidelobe);
    std::cout << "Peak sidelobe (dB) " << psl << "  Half-power width (s) " << width << '\n';
    return (psl > -33 && psl < -30 && std::abs(width * bandwidth - 1.44) < 0.08) ? 0 : 1;
}
