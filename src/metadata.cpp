#include "s1_decoder.h"

#include <filesystem>
#include <fstream>
#include <nlohmann/json.hpp>

void S1_Decoder::_record_grid(const L0Packet& packet, int index, std::size_t rows, Level level)
{
    const auto offset = _grids.empty() ? 0 : _grids.back().row_offset + _grids.back().rows;
    const double pri = packet.get_pri() * 1e-6;
    const double rate = packet.get_range_sample_rate() * 1e6;
    if (pri <= 0 || rate <= 0)
        throw std::runtime_error("Invalid packet sampling interval");

    _grids.push_back({
        .source_index = index,
        .row_offset = offset,
        .rows = rows,
        .cols = 2u * packet.get_num_quads(),
        .leading_padding = 0,
        .coarse_time = packet.secondary_header("coarse_time"),
        .fine_time = packet.secondary_header("fine_time"),
        .range_rate_hz = rate,
        .first_range_m = level == Level::Raw ? packet.receive_start_time_s() * SPEED_OF_LIGHT / 2
                                             : packet.get_slant_ranges(1).front(),
        .input_prf_hz = 1.0 / pri,
        .pulse_length_s = packet.get_pulse_length() * 1e-6,
        .chirp_rate_hz_per_s = packet.get_tx_ramp_rate() * 1e12,
        .start_frequency_hz = packet.get_start_frequency() * 1e6,
        .polarization = {packet.get_tx_polarization(), packet.get_rx_polarization()},
        .focus = std::nullopt,
        .doppler = std::nullopt
    });
}

void S1_Decoder::write_raw_metadata(const std::string& filename) const
{
    _write_metadata(filename, Level::Raw);
}

void S1_Decoder::write_range_compression_metadata(const std::string& filename) const
{
    _write_metadata(filename, Level::Range);
}

void S1_Decoder::write_range_doppler_metadata(const std::string& filename) const
{
    _write_metadata(filename, Level::Doppler);
}

void S1_Decoder::write_azimuth_compression_metadata(const std::string& filename) const
{
    _write_metadata(filename, Level::Azimuth);
}

void S1_Decoder::_write_metadata(const std::string& filename, Level level) const
{
    if (_level != level || _grids.empty())
        throw std::logic_error("Metadata writer does not match the last processed product");

    using nlohmann::json;
    const auto& last = _grids.back();
    std::size_t width = 0;
    for (const auto& grid : _grids)
        width = std::max(width, grid.cols + grid.leading_padding);

    json info = {
        {"schema_version", 1},
        {"source_file", std::filesystem::path(_filename).filename().string()},
        {"swath", _swath},
        {"radar_frequency_hz", CENTER_FREQ},
        {"rows", last.row_offset + last.rows},
        {"cols", width},
        {"segments", json::array()}
    };
    if (level == Level::Azimuth && _state_vectors.times.size() >= 2)
    {
        // Same GPS epoch as the packet timestamps. Keep full double precision
        // so repeat-pass registration can interpolate in Earth-fixed coordinates.
        info["orbit"] = {
            {"frame", "ECEF"},
            {"time_source", "pod_preferred"},
            {"gps_seconds", _state_vectors.times},
            {"position_m", _state_vectors.positions},
            {"velocity_m_s", _state_vectors.velocities}
        };
    }
    if (level == Level::Azimuth && !_radiometry.empty())
        info["radiometry"] = json::parse(_radiometry);
    const auto& cal = calibration();
    auto& summary = info["instrument_calibration"];
    summary = {
        {"status", cal.status},
        {"requested", _processing.compensate_instrument_delay},
        {"applied", _processing.compensate_instrument_delay && level != Level::Raw},
        {"packet_count", cal.packet_count},
        {"valid_sequences", cal.sequences.size()},
        {"rejected_sequences", cal.rejected_sequences}
    };
    if (!cal.sequences.empty())
    {
        summary["method"] = cal.method;
        summary["sampling_rate_hz"] = cal.sampling_rate_hz;
        summary["reference_source"] = "first_calibration_sample";
        summary["instrument_delay_s"] = cal.delay_s;
        summary["delay_stddev_s"] = cal.stddev_s;
        summary["range_equivalent_m"] = cal.delay_s * SPEED_OF_LIGHT / 2;
        for (const auto& seq : cal.sequences)
            summary["sequences"].push_back({
                {"first_pri", seq.first_pri},
                {"peak_samples", seq.peak_samples},
                {"delay_s", seq.delay_s},
                {"peak_to_rms_db", seq.peak_to_rms_db}
            });
    }
    switch (level)
    {
        case Level::Raw: info["processing_level"] = "raw"; break;
        case Level::Range: info["processing_level"] = "range_compressed"; break;
        case Level::Doppler: info["processing_level"] = "range_doppler"; break;
        case Level::Azimuth: info["processing_level"] = "azimuth_compressed"; break;
    }

    for (const auto& grid : _grids)
    {
        const double spacing = SPEED_OF_LIGHT / (2 * grid.range_rate_hz);
        json segment = {
            {"source_index", grid.source_index},
            {"row_offset", grid.row_offset},
            {"rows", grid.rows},
            {"valid_cols", grid.cols},
            {"first_valid_col", grid.leading_padding},
            {"polarization", grid.polarization},
            {"first_packet_coarse_time", grid.coarse_time},
            {"first_packet_fine_time", grid.fine_time},
            {"input_prf_hz", grid.input_prf_hz},
            {"range_sampling_rate_hz", grid.range_rate_hz},
            {"range_spacing_m", spacing},
            {"starting_slant_range_m", grid.first_range_m - grid.leading_padding * spacing},
            {"pulse_duration_s", grid.pulse_length_s},
            {"chirp_rate_hz_per_s", grid.chirp_rate_hz_per_s},
            {"pulse_start_frequency_hz", grid.start_frequency_hz},
            {"chirp_bandwidth_hz", std::abs(grid.chirp_rate_hz_per_s) * grid.pulse_length_s}
        };
        auto record_window = [&](const std::string& axis, double alpha) {
            segment[axis + "_window"] = alpha == 1 ? "none" : alpha == 0.5 ? "hann" :
                                        alpha == 0.54 ? "hamming" : "generalized_cosine";
            segment[axis + "_window_coefficient"] = alpha;
        };
        if (level != Level::Raw) record_window("range", _processing.range_alpha);
        if (level == Level::Azimuth) record_window("azimuth", _processing.azimuth_alpha);

        if (level == Level::Doppler)
        {
            const double step = grid.input_prf_hz / grid.rows;
            segment["doppler_bin_spacing_hz"] = step;
            segment["first_doppler_bin_hz"] = -double(grid.rows / 2) * step;
        }
        else
        {
            segment["azimuth_sampling_rate_hz"] = grid.focus
                ? grid.focus->sampling_rate_hz : grid.input_prf_hz;
        }
        if (level == Level::Azimuth && grid.azimuth_spacing_m > 0)
            segment["azimuth_spacing_m"] = grid.azimuth_spacing_m;
        if (level == Level::Azimuth && grid.focus)
        {
            segment["input_rows"] = grid.input_rows;
            segment["azimuth_start_offset_s"] =
                (grid.input_rows / 2) / grid.input_prf_hz + grid.focus->start_from_center_s;
            segment["doppler_bandwidth_hz"] = grid.doppler_bandwidth_hz;
        }
        if (grid.doppler)
        {
            segment["doppler_centroid"] = {
                {"coefficients", grid.doppler->coefficients},
                {"reference_time_s", grid.doppler->reference_time_s},
                {"end_time_s", grid.doppler->end_time_s},
                {"steering_offset_hz", grid.doppler->steering_offset_hz},
                {"fine_estimates", json::array()}
            };
            auto& estimates = segment["doppler_centroid"]["fine_estimates"];
            for (const auto& e : grid.doppler->estimates)
                estimates.push_back({
                    {"slant_range_time_s", e.time_s}, {"frequency_hz", e.frequency_hz},
                    {"coherence", e.coherence}, {"residual_hz", e.residual_hz},
                    {"weight", e.weight}
                });
        }
        info["segments"].push_back(std::move(segment));
    }

    const auto contents = info.dump(2);
    std::ofstream file(filename);
    file << contents << '\n';
    file.close();
    if (!file) throw std::runtime_error("Failed to write metadata to " + filename);
}

// Freeze the selected profile for the whole swath, including its provenance.
void S1_Decoder::_apply_radiometry(CF_VEC_2D& data)
{
    using nlohmann::json;
    const auto& g = _grids.back();
    if (_radiometry.empty())
    {
        std::ifstream in(_processing.radiometric_profile);
        if (!in) throw std::runtime_error("Cannot read " + _processing.radiometric_profile);
        const auto doc = json::parse(in);
        if ((doc.at("method") != "grd_sigma0_v1" && doc.at("method") != "l0_iw_sigma0_v1") || !doc.at("swaths").contains(_swath))
            throw std::invalid_argument("Expected IW sigma0 profile for " + _swath);
        _radiometry = json{{"method", doc.at("method")}, {"power", "sigma0"},
                           {"reference", doc.at("reference")},
                           {"profile", doc.at("swaths").at(_swath)}}.dump();
    }
    const auto p = json::parse(_radiometry).at("profile");
    if (!g.focus || p.at("source_file") != std::filesystem::path(_filename).filename().string()
        || p.at("polarization") != g.polarization || p.at("range_alpha") != _processing.range_alpha
        || p.at("azimuth_alpha") != _processing.azimuth_alpha
        || p.at("bandwidth_hz") != g.doppler_bandwidth_hz
        || p.at("delay") != _processing.compensate_instrument_delay)
        throw std::invalid_argument("Radiometric profile does not match acquisition or processing settings");

    const auto& curve = p.contains("bursts") ? p.at("bursts").at(std::to_string(g.source_index)) : p;
    const auto x = curve.at("range_m").get<std::vector<double>>();
    const auto db = curve.at("gain_db").get<std::vector<double>>();
    if (x.size() < 2 || x.size() != db.size() || !std::is_sorted(x.begin(), x.end())
        || std::adjacent_find(x.begin(), x.end()) != x.end())
        throw std::invalid_argument("Invalid radiometric range grid");
    std::vector<double> gains(g.cols);
    size_t j = 1;
    for (size_t i = 0; i < g.cols; ++i)
    {
        const double r = g.first_range_m + i * SPEED_OF_LIGHT / (2 * g.range_rate_hz);
        while (j + 1 < x.size() && r > x[j]) ++j;
        const double t = std::clamp((r - x[j-1]) / (x[j] - x[j-1]), 0., 1.);
        gains[i] = std::pow(10., std::lerp(db[j-1], db[j], t) / 20.);
        if (!std::isfinite(gains[i]) || gains[i] <= 0)
            throw std::invalid_argument("Invalid radiometric amplitude gain");
    }
    const auto rows = curve.value("row_db", std::vector<double>(data.size(), 0.));
    if (rows.size() != data.size()) throw std::invalid_argument("Radiometric burst length mismatch");
    for (size_t j = 0; j < data.size(); ++j)
    {
        const double factor = std::pow(10., rows[j] / 20.);
        if (!std::isfinite(factor) || factor <= 0)
            throw std::invalid_argument("Invalid azimuth amplitude gain");
        for (size_t i = 0; i < data[j].size(); ++i)
            data[j][i] *= gains.at(i) * factor;
    }
}
