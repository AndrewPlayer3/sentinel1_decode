#include "doppler.h"

double steering_offset_hz(const PACKET_VEC_1D& packets, const PACKET_VEC_2D& bursts,
                          double dc_rate, double prf)
{
    // Match the received beam addresses to a complete sweep of this swath.
    // The nominal sweep need not be symmetric about beam address 512.
    const auto& reference = *std::max_element(bursts.begin(), bursts.end(),
        [](const auto& a, const auto& b) { return a.size() < b.size(); });
    if (reference.size() <= packets.size()) return 0;

    const size_t missing = reference.size() - packets.size();
    auto same_beam = [](const L0Packet& a, const L0Packet& b) {
        return a.get_azimuth_beam_angle() == b.get_azimuth_beam_angle();
    };
    // A cut at either file boundary leaves a prefix or suffix of the sweep.
    if (std::equal(packets.begin(), packets.end(), reference.begin(), same_beam))
        return -dc_rate * missing / (2 * prf);
    if (std::equal(packets.begin(), packets.end(), reference.begin() + missing, same_beam))
        return dc_rate * missing / (2 * prf);
    return 0; // Don't assume that internal packet loss is a boundary cut.
}

namespace {
void unwrap(D_VEC_1D& hz, double prf)
{
    // Select the PRF branch nearest broadside for the circular mean. Keep
    // each block on the nearest branch to this anchor, even across Nyquist.
    cdouble mean{};
    for (double f : hz) mean += std::polar(1., 2 * PI * f / prf);
    const double anchor = std::arg(mean) * prf / (2 * PI);
    for (double& f : hz) f = anchor + std::remainder(f - anchor, prf);
}

D_VEC_1D robust_fit(const D_VEC_1D& x, const D_VEC_1D& hz, D_VEC_1D& weights)
{
    // A zero-power burst has no measured centroid. Keep its confidence zero.
    if (std::count_if(weights.begin(), weights.end(), [](double w){return w > 0;}) < 3)
        return {0, 0, 0};
    const auto base = weights;
    auto fit = polyfit(x, hz, weights);
    D_VEC_1D residual(x.size());
    for (int pass = 0; pass < 5; ++pass)
    {
        for (size_t i = 0; i < x.size(); ++i)
            residual[i] = std::abs(hz[i] - polyval(fit, x[i]));
        auto sorted = residual;
        auto mid = sorted.begin() + sorted.size()/2;
        std::nth_element(sorted.begin(), mid, sorted.end());
        // Huber weights with a 1 Hz floor on the clipping threshold.
        const double limit = std::max(1., 2.5 * 1.4826 * *mid);
        for (size_t i = 0; i < x.size(); ++i)
            weights[i] = base[i] * limit / std::max(limit, residual[i]);
        fit = polyfit(x, hz, weights);
    }
    return fit;
}
}

D_VEC_1D get_doppler_centroid(
    CF_VEC_2D& data, const double& dc_rate, double offset_hz,
    L0Packet& packet, const int& num_rng_blocks, DopplerPolynomial* polynomial)
{
    const int rows = data.size(), cols = data.at(0).size();
    const int blocks = std::min(cols, num_rng_blocks);
    if (rows < 2 || blocks < 3) throw std::invalid_argument("Insufficient samples for Doppler fit");
    const double pri = packet.get_pri() * 1e-6;
    const double prf = 1 / pri;
    const auto times = packet.get_slant_range_times(cols);
    const double span = times.back() - times.front();

    CF_VEC_1D lag(cols);
    D_VEC_1D power(cols);
    for (int i = 0; i < rows - 1; ++i)
    {
        // Difference of quadratic deramp phases at pulses i and i+1.
        const double midpoint = (i + 1 - rows * 0.5) * pri;
        const auto phase = std::polar(1., 2 * PI * pri * (dc_rate * midpoint + offset_hz));
        for (int j = 0; j < cols; ++j)
        {
            const auto a = data[i][j], b = data[i+1][j];
            lag[j] += phase * b * std::conj(a);
            power[j] += 0.5 * (std::norm(a) + std::norm(b));
        }
    }

    D_VEC_1D x(blocks), hz(blocks), coherence(blocks), weights(blocks);
    for (int k = 0; k < blocks; ++k)
    {
        const int begin = k * cols / blocks, end = (k + 1) * cols / blocks;
        x[k] = 0.5 * (begin + end - 1) / (cols - 1);
        cdouble sum{};
        // Normalize each range cell so one bright reflector cannot dominate.
        for (int j = begin; j < end; ++j)
            if (power[j] > 0) sum += lag[j] / power[j];
        hz[k] = std::arg(sum) * prf / (2 * PI);
        coherence[k] = std::min(1., std::abs(sum) / (end - begin));
        weights[k] = coherence[k] * coherence[k];
    }
    unwrap(hz, prf);
    const auto fit = robust_fit(x, hz, weights);
    if (polynomial)
    {
        *polynomial = {{fit[0], fit[1]/span, fit[2]/(span*span)}, times.front(), times.back(), offset_hz, {}};
        for (int k = 0; k < blocks; ++k)
            polynomial->estimates.push_back({times.front() + x[k]*span, hz[k], coherence[k],
                                             hz[k] - polyval(fit, x[k]), weights[k]});
    }

    D_VEC_1D result(cols);
    for (int j = 0; j < cols; ++j)
        result[j] = polyval(fit, double(j) / (cols - 1));
    std::cout << "Unwrapped F_DC: " << result.front() << ", " << result.back() << std::endl;
    return result;
}

double get_doppler_centroid_rate(PACKET_VEC_1D& burst_packets, const double& velocity)
{
    double pri = burst_packets[0].get_pri() * 1e-6;
    double first_angle = burst_packets.front().get_azimuth_beam_angle();
    double last_angle = burst_packets.back().get_azimuth_beam_angle();
    double antenna_steering_rate = ((last_angle - first_angle) / (pri * burst_packets.size()));

    return (-2 * velocity * antenna_steering_rate) / WAVELENGTH;
}
