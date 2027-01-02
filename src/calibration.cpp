#include "calibration.h"
#include "signal_processing.h"
#include <algorithm>
#include <optional>

namespace {
using Pulses = std::vector<const L0Packet*>;

// Phase-coded pulses alternate polarity. The passive APDN path is uncoded.
CF_VEC_1D spectrum(const Pulses& pulses, size_t first, size_t count, bool coded = true)
{
    CF_VEC_1D sum(2 * pulses[first]->get_num_quads());
    for (size_t i = 0; i < count; ++i)
    {
        auto packet = *pulses[first+i]; // Decode without caching samples on the source packets.
        const auto samples = packet.get_signal();
        if (samples.size() != sum.size()) throw std::runtime_error("Calibration length mismatch");
        const double sign = coded && i % 2 ? -1.0 : 1.0;
        for (size_t k = 0; k < sum.size(); ++k) sum[k] += sign * samples[k];
    }
    for (auto& z : sum) z /= double(count);
    compute_1d_dft_in_place(sum, 0, false);
    return sum;
}

std::optional<CalibrationSequence> reconstruct(const Pulses& p, bool full)
{
    const auto& header = *p.front();
    const int n = 2 * header.get_num_quads();
    if (n != 6048 || header.secondary_header("range_decimation") != 0) return {};
    const double fs = header.get_range_sample_rate(); // MHz
    const int length = header.get_replica_chirp_length();
    if (length <= 0 || length > n)
        return {};
    for (const auto* packet : p)
        if (packet->get_num_quads() != header.get_num_quads() ||
            packet->secondary_header("range_decimation") != 0 ||
            packet->secondary_header("baq_mode") != 0 ||
            packet->get_user_data_length() < 5 * header.get_num_quads() ||
            packet->get_pulse_length() != header.get_pulse_length() ||
            packet->get_start_frequency() != header.get_start_frequency() ||
            packet->get_tx_ramp_rate() != header.get_tx_ramp_rate())
            return {};

    // Both layouts put EPDN at offset 40. The short layout carries
    // eight TA pulses but no passive APDN measurement.
    const auto tx = spectrum(p, full ? 0 : 20, 12);
    const auto rx = spectrum(p, full ? 20 : 0, 20);
    const auto epdn = spectrum(p, 40, 20);
    CF_VEC_1D ta, apdn;
    if (full)
    {
        ta = spectrum(p, 60, 20);
        apdn = spectrum(p, 80, 40, false);
    }
    CF_VEC_1D nominal(n), replica(n), cross(n);
    const double f0 = header.get_start_frequency(), rate = header.get_tx_ramp_rate();
    for (int j = 0; j < length; ++j)
    {
        const double t = j / fs; // microseconds from transmit start
        nominal[j] = std::polar(1., 2*PI*t*(f0 + 0.5*rate*t));
    }
    compute_1d_dft_in_place(nominal, 0, false);
    // Stay inside the 100 MHz passband to avoid dividing by stopband noise.
    const int limit = int(47.0*n/fs);
    for (int j = -limit; j <= limit; ++j)
    {
        const int k = (j+n)%n;
        if (std::norm(epdn[k]) == 0 || (full && std::norm(apdn[k]) == 0)) return {};
        replica[k] = tx[k]*rx[k]/epdn[k];
        if (full) replica[k] *= ta[k]/apdn[k];
        cross[k] = replica[k]*std::conj(nominal[k]);
    }
    const auto corr = compute_1d_dft(cross, 0, true);
    double energy = 0;
    int peak = 0;
    for (int j = 0; j < n; ++j)
    {
        energy += std::norm(corr[j]);
        if (std::norm(corr[j]) > std::norm(corr[peak])) peak = j;
    }
    if (!(energy > 0 && std::isfinite(energy))) return {};
    const double quality = 10*std::log10(n*std::norm(corr[peak])/energy);
    if (quality < 15) return {}; // Reject noise-like correlations.

    // Evaluate the continuous correlation around the FFT maximum.
    auto power = [&](double lag) {
        std::complex<double> sum{};
        for (int j = -limit; j <= limit; ++j)
            sum += cross[(j+n)%n] * std::polar(1., 2*PI*j*lag/n);
        return std::norm(sum);
    };
    double lo = peak-0.7, hi = peak+0.7;
    for (int step = 0; step < 36; ++step)
    {
        const double a = (2*lo+hi)/3, b = (lo+2*hi)/3;
        if (power(a) < power(b)) lo = a;
        else hi = b;
    }
    const double lag = (lo+hi)/2;
    // A valid timing peak must place the complete pulse inside the packet.
    if (lag < 0 || lag + length > n) return {};
    compute_1d_dft_in_place(replica, 0, true);
    return CalibrationSequence{header.secondary_header("pri_count"), lag,
        lag/(fs*1e6), quality, std::move(replica)};
}
} // namespace

InstrumentCalibration estimate_calibration(const PACKET_VEC_1D& packets)
{
    InstrumentCalibration result;
    Pulses pulses;
    bool full = false;
    for (const auto& packet : packets)
    {
        const int type = packet.secondary_header("signal_type");
        if (type < 8) continue;
        const auto swath = packet.get_swath();
        if (swath != "IW1_100MHz_CAL" && swath != "IW1_100MHz_TXCAL") continue;
        if (packet.get_rx_polarization() != 'V' || packet.get_tx_polarization() != 'V')
        {
            result.status = "unsupported_polarization";
            return result;
        }
        full |= type == 12 || type == 15;
        pulses.push_back(&packet);
    }
    result.packet_count = pulses.size();
    if (pulses.empty()) return result;
    result.method = full ? "tx_rx_ta_over_epdn_apdn" : "tx_rx_over_epdn";
    // Recognize complete VV calibration cycles by signal type and PRI continuity.
    // Never downgrade an incomplete five-channel cycle to a three-channel one.
    using Group = std::pair<int,int>;
    // Signal codes 8/9/10/11/12/15 = TX/RX/EPDN/TA/APDN/TX isolation.
    const std::vector<Group> groups = full ?
        std::vector<Group>{{8,12},{15,8},{9,20},{10,20},{11,20},{12,20},{12,20}} :
        std::vector<Group>{{9,20},{8,12},{11,8},{10,20}};
    const int first = groups.front().first;
    for (size_t start = 0; start < pulses.size();)
    {
        size_t end = start+1;
        while (end < pulses.size() && !(pulses[end]->secondary_header("signal_type") == first &&
               pulses[end-1]->secondary_header("signal_type") != first)) ++end;
        size_t pos = start;
        bool valid = true;
        for (auto [type,count] : groups)
            for (int j = 0; j < count && valid; ++j, ++pos)
                valid = pos < end && pulses[pos]->secondary_header("signal_type") == type &&
                    (j == 0 || int64_t(pulses[pos]->secondary_header("pri_count")) -
                               pulses[pos-1]->secondary_header("pri_count") == 1);
        std::optional<CalibrationSequence> sequence;
        if (valid && pos == end)
        {
            try { sequence = reconstruct(Pulses(pulses.begin()+start, pulses.begin()+end), full); }
            catch (const std::runtime_error&) { /* Unusable calibration must not discard imagery. */ }
        }
        if (sequence)
        {
            result.sampling_rate_hz = pulses[start]->get_range_sample_rate()*1e6;
            result.sequences.push_back(std::move(*sequence));
        }
        else ++result.rejected_sequences;
        start = end;
    }
    if (result.sequences.empty())
    {
        result.status = "no_valid_sequences";
        return result;
    }
    result.status = "estimated";
    for (const auto& seq : result.sequences) result.delay_s += seq.delay_s;
    result.delay_s /= result.sequences.size();
    for (const auto& seq : result.sequences)
        result.stddev_s += std::pow(seq.delay_s-result.delay_s, 2);
    result.stddev_s = std::sqrt(result.stddev_s/result.sequences.size());
    return result;
}
