#pragma once

#include <set>
#include <optional>
#include <regex>
#include "packet.h"
#include "image_formation.h"
#include "misc_types.h"
#include "state_vectors.h"
#include "structs.h"
#include "doppler.h"
#include "calibration.h"


struct ProcessingOptions
{
    // Generalized cosine windows. Alpha = 1 gives rectangular weighting.
    double range_alpha = DEFAULT_RANGE_ALPHA;
    double azimuth_alpha = DEFAULT_AZIMUTH_ALPHA;
    double doppler_bandwidth_hz = 330;
    bool compensate_instrument_delay = false;
    std::string radiometric_profile;
};

class S1_Decoder {
private:

    ProcessingOptions _processing;
    InstrumentCalibration _calibration;
    std::string _filename;

    enum class Level { Raw, Range, Doppler, Azimuth };

    // A swath may contain independently sampled IW bursts or padded stripmap blocks.
    struct Grid
    {
        int source_index;
        std::size_t row_offset, rows, cols, leading_padding;
        int coarse_time, fine_time;
        double range_rate_hz, first_range_m, input_prf_hz;
        double pulse_length_s, chirp_rate_hz_per_s, start_frequency_hz;
        std::string polarization;
        std::optional<FocusedTimeGrid> focus;
        std::optional<DopplerPolynomial> doppler;
        double azimuth_spacing_m = 0;
        double doppler_bandwidth_hz = 0;
        std::size_t input_rows = 0;
    };

    std::string _radiometry;
    void _apply_radiometry(CF_VEC_2D& data);
    std::string _swath;
    std::optional<Level> _level;
    std::vector<Grid> _grids;
    void _record_grid(const L0Packet& packet, int index, std::size_t rows, Level level);
    void _write_metadata(const std::string& filename, Level level) const;
    CF_VEC_2D _range_product(PACKET_VEC_1D& packets, int index, bool doppler);

    bool _use_eccm = false;
    int _eccm_detection_threshold;
    int _eccm_mitigation_threshold;

    PACKET_VEC_1D _flat_packets;

    D_VEC_1D _times;

    std::unordered_map<std::string, int> _swath_counts;

    std::unordered_map<std::string, PACKET_VEC_2D> _echo_packets;
    std::unordered_map<std::string, PACKET_VEC_2D> _cal_packets;

    STATE_VECTORS _state_vectors;

    void _validate_request(const std::string& swath, const int& burst=0);

    CF_VEC_2D _get_cal_swath(const std::string& swath);

    CF_VEC_2D _range_compress(PACKET_VEC_1D& packets, const bool& do_ifft=true, const bool& do_azimuth_fft=false, const std::string& cf32_file="");
    CF_VEC_2D _azimuth_compress(PACKET_VEC_1D& packets, int index, const bool& tops_mode=false, const std::string& cf32_file="");

    CF_VEC_2D _get_range_compressed_swath_sm(const std::string& swath, const bool& range_doppler=false);
    CF_VEC_2D _get_range_compressed_swath_iw(const std::string& swath, const bool& range_doppler=false);

    CF_VEC_2D _get_azimuth_compressed_swath_sm(const std::string& swath);
    CF_VEC_2D _get_azimuth_compressed_swath_iw(const std::string& swath);

public:

    S1_Decoder() {}

    S1_Decoder(const std::string& filename, ProcessingOptions processing = {})
        : _processing(processing)
    {
        _filename = filename;
        _set_packets();
        _set_state_vectors();
    }

    void _set_state_vectors()
    {
        _state_vectors = STATE_VECTORS(_flat_packets);
    }

    void _set_packets();
    [[nodiscard]] const InstrumentCalibration& calibration() const { return _calibration; }

    // Indexed by original burst number, including when earlier bursts were skipped.
    [[nodiscard]] std::optional<DopplerPolynomial> get_doppler_polynomial(int burst) const;

    void write_raw_metadata(const std::string& filename) const;
    void write_range_compression_metadata(const std::string& filename) const;
    void write_range_doppler_metadata(const std::string& filename) const;
    void write_azimuth_compression_metadata(const std::string& filename) const;

    void apply_eccm() {_use_eccm = true;}
    void apply_eccm(const int& detection_threshold, const int& mitigation_threshold);

    [[nodiscard]] STATE_VECTORS get_state_vectors();

    [[nodiscard]] CF_VEC_2D get_burst(const std::string& swath, const int& burst);
    [[nodiscard]] CF_VEC_2D get_swath(const std::string& swath);

    [[nodiscard]] CF_VEC_2D get_range_compressed_burst(const std::string& swath, const int& burst, const bool& range_doppler=false);
    [[nodiscard]] CF_VEC_2D get_range_compressed_swath(const std::string& swath, const bool& range_doppler=false);

    [[nodiscard]] CF_VEC_2D get_azimuth_compressed_burst(const std::string& swath, const int& burst, const std::string& cf32_file="");
    [[nodiscard]] CF_VEC_2D get_azimuth_compressed_swath(const std::string& swath);
};
