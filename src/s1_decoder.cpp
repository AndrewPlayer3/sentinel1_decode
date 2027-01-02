#include "s1_decoder.h"
#include <algorithm>
#include <numeric>

bool is_sm(const std::string& swath) { return STRIPMAP_SWATHS.contains(swath); }
bool is_iw(const std::string& swath) { return IW_SWATHS.contains(swath); }
bool is_ew(const std::string& swath) { return EW_SWATHS.contains(swath); }
bool is_wv(const std::string& swath) { return WV_SWATHS.contains(swath); }
bool is_cal(const std::string& swath) { return CAL_SWATHS.contains(swath); }

STATE_VECTORS S1_Decoder::get_state_vectors() { return _state_vectors; }


std::optional<DopplerPolynomial> S1_Decoder::get_doppler_polynomial(int burst) const
{
    if (_level == Level::Azimuth)
        for (const auto& grid : _grids)
            if (grid.source_index == burst) return grid.doppler;
    return std::nullopt;
}


void S1_Decoder::_set_packets()
{
    _flat_packets = get_packets(_filename, 0);
    _calibration = estimate_calibration(_flat_packets);

    for (L0Packet packet : _flat_packets) 
    {
        _swath_counts[packet.get_swath()]++;
    }

    for (std::pair<std::string, int> swath_count : _swath_counts)
    {
        std::string name = swath_count.first;
        if (ECHO_SWATHS.contains(name))  
        {
            _echo_packets[name] = get_packets_in_bursts(_flat_packets, name);
        }
        else if (CAL_SWATHS.contains(name))
        {
            _cal_packets[name] = get_packets_in_bursts(_flat_packets, name, true);
        }
    }
}


void S1_Decoder::apply_eccm(const int& detection_threshold, const int& mitigation_threshold)
{
    _use_eccm = true;
    _eccm_detection_threshold = detection_threshold;
    _eccm_mitigation_threshold = mitigation_threshold;
}


void S1_Decoder::_validate_request(const std::string& swath, const int& burst)
{
    _grids.clear();
    _level.reset();
    _swath = swath;
    _radiometry.clear();
    try
    {
        _swath_counts.at(swath);
    }
    catch(const std::exception& e)
    {
        std::cout << "The requested swath, " << swath << ", does not exist in the data." 
                  << " The available swaths are: " << std::endl;

        for (std::pair<std::string, int> swath_count : _swath_counts)
        {
            std::cout << swath_count.first << std::endl;
        }
    
        std::exit(1);
    }

    if (burst)
    {
        int num_bursts = 0;
        try
        {
            if (is_cal(swath))
            {
                num_bursts = _cal_packets.at(swath).size();
                _cal_packets.at(swath).at(burst);
            }
            else
            {
                num_bursts = _echo_packets.at(swath).size();
                _echo_packets.at(swath).at(burst);
            }
        }
        catch(const std::exception& e)
        {
            std::cout << "The requested burst, " << burst << ", does not exist in the data." 
                    << " There are "<< num_bursts << " bursts in swath " << swath << "."
                    << std::endl;

            std::exit(1);
        }
    }
}


CF_VEC_2D S1_Decoder::get_burst(
    const std::string& swath,
    const int& burst
) {
    _validate_request(swath, burst);
    
    PACKET_VEC_1D burst_packets = _echo_packets[swath][burst];

    int num_packets = burst_packets.size();
    int num_samples = 2 * burst_packets[0].get_num_quads();

    CF_VEC_2D signals(num_packets, CF_VEC_1D(num_samples));

    #pragma omp parallel for 
    for (int i = 0; i < num_packets; i++)
    {
        L0Packet packet = burst_packets[i];
        signals[i] = packet.get_signal();
    }

    _record_grid(burst_packets.front(), burst, signals.size(), Level::Raw);
    _level = Level::Raw;
    return signals;
}


CF_VEC_2D S1_Decoder::_get_cal_swath(const std::string& swath)
{
    PACKET_VEC_2D swath_packets = _cal_packets[swath];

    int num_packets = swath_packets[0].size();
    int num_samples = 2 * swath_packets[0][0].get_num_quads();

    CF_VEC_2D signals(num_packets, CF_VEC_1D(num_samples));

    #pragma omp parallel for
    for (int i = 0; i < num_packets; i++)
    {
        L0Packet packet = swath_packets[0][i];
        CF_VEC_1D signal = packet.get_signal();
        signals[i] = signal;
    }

    _record_grid(swath_packets[0].front(), 0, signals.size(), Level::Raw);
    _level = Level::Raw;
    return signals;
}


CF_VEC_2D S1_Decoder::get_swath(const std::string& swath)
{
    _validate_request(swath);

    PACKET_VEC_2D swath_packets;

    if (is_iw(swath)) swath_packets = _echo_packets[swath];
    else if (is_sm(swath)) swath_packets = get_azimuth_blocks(_echo_packets[swath][0]).first;
    else if (is_cal(swath)) return _get_cal_swath(swath);
    else throw(std::domain_error("Only IW and SM modes are currently supported."));

    int num_bursts = swath_packets.size();
    int num_packets_total = 0;
    int max_samples = 0;

    INT_VEC_1D first_packet_index(num_bursts);

    for (int i = 0; i < num_bursts; i++)
    {
        int num_packets = swath_packets[i].size();
        num_packets_total += num_packets;
        L0Packet packet = swath_packets[i][0];
        int num_samples = 2 * packet.get_num_quads();
        first_packet_index[i] = i == 0 ? 0 : first_packet_index[i-1] + swath_packets[i-1].size();
        if (num_samples > max_samples) max_samples = num_samples;
    }

    std::cout << "Number of Bursts: "  << num_bursts  << "\n"
              << "Number of Samples: " << max_samples << std::endl;
    std::cout << "Number of Total Packets: " << num_packets_total << std::endl;

    CF_VEC_2D signals(num_packets_total, CF_VEC_1D(max_samples));

    for (int i = 0; i < num_bursts; i++)
    {
        std::cout << "Processing " << (is_sm(swath) ? "block " : "burst ")
                  << i + 1 << " of " << num_bursts << std::endl;

        PACKET_VEC_1D& burst = swath_packets[i];

        int num_packets = burst.size();
        _record_grid(burst.front(), i, num_packets, Level::Raw);

        #pragma omp parallel for
        for (int j = 0; j < num_packets; j++)
        {
            L0Packet packet = burst[j];
            CF_VEC_1D signal = packet.get_signal();
            int index = first_packet_index[i] + j;
            signals[index] = signal;
        }
    }
    _level = Level::Raw;
    return signals;
}


CF_VEC_2D S1_Decoder::get_range_compressed_burst(
    const std::string& swath,
    const int& burst,
    const bool& range_doppler
) {
    _validate_request(swath, burst);

    PACKET_VEC_1D burst_packets = _echo_packets[swath][burst];

    auto result = _range_product(burst_packets, burst, range_doppler);
    _level = range_doppler ? Level::Doppler : Level::Range;
    return result;
}


CF_VEC_2D S1_Decoder::_range_product(PACKET_VEC_1D& packets, int index, bool doppler)
{
    auto result = _range_compress(packets, true, doppler);
    _record_grid(packets.front(), index, result.size(), doppler ? Level::Doppler : Level::Range);
    return result;
}


CF_VEC_2D S1_Decoder::_get_range_compressed_swath_sm(
    const std::string& swath,
    const bool& range_doppler
) {    
    PACKET_VEC_1D burst_packets = _echo_packets[swath][0];

    std::pair<PACKET_VEC_2D, int> azimuth_block_pair = get_azimuth_blocks(burst_packets);
    int max_size = azimuth_block_pair.second;
    PACKET_VEC_2D azimuth_blocks = std::move(azimuth_block_pair.first);

    std::cout << "Number of Azimuth Blocks: " << azimuth_blocks.size() << std::endl;

    if (azimuth_blocks.size() == 1)
    {
        std::cout << "Processing block 1 of 1" << std::endl;
        return _range_product(azimuth_blocks[0], 0, range_doppler);
    }

    CF_VEC_2D range_compressed;

    for (unsigned int i = 0; i < azimuth_blocks.size(); i++)
    {        
        std::cout << "Processing block " << i + 1 << " of " << azimuth_blocks.size() << std::endl;
        CF_VEC_2D range_compressed_az_block = _range_product(azimuth_blocks[i], i, range_doppler);

        int rows = range_compressed_az_block.size();
        int size = range_compressed_az_block[0].size();
        int diff = max_size - size;
        _grids.back().leading_padding = diff;

        for (int i = 0; i < rows; i++)
        {
            CF_VEC_1D row = range_compressed_az_block.front();
            range_compressed_az_block.erase(range_compressed_az_block.begin());
            for (int j = 0; j < diff; j++)
            {
                row.emplace(row.begin(), std::complex<double>(0.0));
            }
            range_compressed.push_back(row);
        }
    }

    return range_compressed;
}


CF_VEC_2D S1_Decoder::_get_range_compressed_swath_iw(
    const std::string& swath,
    const bool& range_doppler
) {
    PACKET_VEC_2D packets = _echo_packets[swath];

    int num_bursts = packets.size();

    CF_VEC_2D range_compressed;

    for (int i = 0; i < num_bursts; i++)
    {
        std::cout << "Processing burst " << i + 1 << " of " << num_bursts << std::endl;
        CF_VEC_2D range_compressed_burst = _range_product(packets[i], i, range_doppler);
        int num_azimuth_lines = range_compressed_burst.size();
        for (int j = 0; j < num_azimuth_lines; j++)
        {
            CF_VEC_1D row = range_compressed_burst.front();
            range_compressed_burst.erase(range_compressed_burst.begin());
            range_compressed.push_back(row);
        }
    }

    return range_compressed;
}


CF_VEC_2D S1_Decoder::get_range_compressed_swath(
    const std::string& swath,
    const bool& range_doppler
) {
    _validate_request(swath);
    CF_VEC_2D result;

    if (is_sm(swath))
    {
        result = _get_range_compressed_swath_sm(swath, range_doppler);
    }
    else if (is_iw(swath))
    {
        result = _get_range_compressed_swath_iw(swath, range_doppler);
    }
    else
    {
        std::string msg = 
            swath + " is not a supported swath type. Only IW and SM imaging modes are supported.";
        throw(std::invalid_argument(msg));
    }
    _level = range_doppler ? Level::Doppler : Level::Range;
    return result;
}


CF_VEC_2D S1_Decoder::get_azimuth_compressed_burst(
    const std::string& swath,
    const int& burst,
    const std::string& cf32_file
) {
    _validate_request(swath, burst);    

    PACKET_VEC_1D packets = _echo_packets[swath][burst];
    if (is_sm(swath) && std::any_of(packets.begin(), packets.end(), [&](const L0Packet& packet) {
            return packet.get_num_quads() != packets.front().get_num_quads();
        }))
        throw std::invalid_argument("Stripmap range width changes within this burst. Process the swath to focus each block separately.");
    auto result = _azimuth_compress(packets, burst, is_iw(swath), cf32_file);
    _level = Level::Azimuth;
    return result;
}


CF_VEC_2D S1_Decoder::_get_azimuth_compressed_swath_iw(const std::string& swath)
{
    PACKET_VEC_2D packets = _echo_packets[swath];

    int num_bursts = packets.size();

    CF_VEC_2D azimuth_compressed;

    for (int i = 0; i < num_bursts; i++)
    {
        std::cout << "Processing burst " << i + 1 << " of " << num_bursts
                  << std::endl
                  << "Burst #" << i << " contains " << packets[i].size() << " packets." 
                  << std::endl; 

        if (packets[i].size() < 1000)
        {
            std::cout << "Burst #" << i 
                      << " does not contain enough packets for image formation, skipping..." 
                      << std::endl;
            continue;
        }

        CF_VEC_2D azimuth_compressed_burst = _azimuth_compress(packets[i], i, true);

        int num_lines = azimuth_compressed_burst.size();

        for (int j = 0; j < num_lines; j++)
        {
            CF_VEC_1D row = azimuth_compressed_burst.front();
            azimuth_compressed_burst.erase(azimuth_compressed_burst.begin());
            azimuth_compressed.push_back(row);
        }
    }

    return azimuth_compressed;
}


CF_VEC_2D S1_Decoder::_get_azimuth_compressed_swath_sm(const std::string& swath)
{
    PACKET_VEC_1D burst_packets = _echo_packets[swath][0];

    std::pair<PACKET_VEC_2D, int> azimuth_block_pair = get_azimuth_blocks(burst_packets);
    int max_size = azimuth_block_pair.second;
    PACKET_VEC_2D azimuth_blocks = std::move(azimuth_block_pair.first);

    std::cout << "Number of Azimuth Blocks: " << azimuth_blocks.size() << std::endl;

    if (azimuth_blocks.size() == 1)
    {
        std::cout << "Processing block 1 of 1" << std::endl;
        return _azimuth_compress(azimuth_blocks[0], 0);
    }

    CF_VEC_2D azimuth_compressed;

    std::size_t num_blocks = azimuth_blocks.size();

    for (unsigned int i = 0; i < num_blocks; i++)
    {
        std::cout << "Processing block " << i + 1 << " of " << num_blocks << std::endl;
        CF_VEC_2D azimuth_compressed_az_block = _azimuth_compress(azimuth_blocks[0], i);

        int rows = azimuth_compressed_az_block.size();
        int size = azimuth_compressed_az_block[0].size();
        int diff = max_size - size;
        _grids.back().leading_padding = diff;

        for (int j = 0; j < rows; j++)
        {
            CF_VEC_1D row = azimuth_compressed_az_block.front();
            azimuth_compressed_az_block.erase(azimuth_compressed_az_block.begin());
            for (int j = 0; j < diff; j++)
            {
                row.emplace(row.begin(), std::complex<double>(0.0));
            }
            azimuth_compressed.push_back(row);
        }

        azimuth_blocks.erase(azimuth_blocks.begin());
        azimuth_blocks.shrink_to_fit();
    }

    return azimuth_compressed;
}


CF_VEC_2D S1_Decoder::get_azimuth_compressed_swath(const std::string& swath)
{
    _validate_request(swath);
    CF_VEC_2D result;

    if (is_sm(swath))
    {
        result = _get_azimuth_compressed_swath_sm(swath);
    }
    else if (is_iw(swath))
    {
        result = _get_azimuth_compressed_swath_iw(swath);
    }
    else
    {
        std::string msg = 
            swath + " is not a supported swath type. Only IW and SM imaging modes are supported.";
        throw(std::invalid_argument(msg));
    }
    _level = Level::Azimuth;
    return result;
}


void pad_radar_data(CF_VEC_2D& radar_data, int chirp_len)
{
    int num_packets = radar_data.size();
    int num_samples = radar_data[0].size();
    int padded_len = num_samples + 2 * chirp_len;
    for (int i = 0; i < num_packets; i++)
    {
        CF_VEC_1D rng_line(padded_len);
        std::transform(
            radar_data[i].begin(), radar_data[i].end(),
            rng_line.begin() + chirp_len, rng_line.begin() + chirp_len,
            [] (std::complex<double>& n, std::complex<double>& m) {return n;}
        );
        radar_data[i] = rng_line;
    }
}


void crop_radar_data(CF_VEC_2D& radar_data, int chirp_len)
{
    for (std::size_t i = 0; i < radar_data.size(); i++)
    {
        CF_VEC_1D temp = radar_data[i];
        radar_data[i] = CF_VEC_1D(temp.begin() + chirp_len, temp.end() - chirp_len);
    }
}


CF_VEC_2D read_cf32(const std::string& file_path)
{
    std::regex pattern(R"(.*_(\d+)_(\d+)\.cf32$)");
    std::smatch match;

    if (!std::regex_match(file_path, match, pattern)) {
        throw std::runtime_error("Invalid filename format: " + file_path);
    }

    int rows = std::stoi(match[1]);
    int cols = std::stoi(match[2]);

    std::ifstream file(file_path, std::ios::binary);
    if (!file) {
        throw std::runtime_error("Unable to open file: " + file_path);
    }

    CF_VEC_2D data(
        rows, std::vector<std::complex<double>>(cols)
    );

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            float real, imag;

            file.read(reinterpret_cast<char*>(&real), sizeof(float));
            file.read(reinterpret_cast<char*>(&imag), sizeof(float));

            if (!file) {
                throw std::runtime_error("Error: Unexpected end of file.");
            }

            data[i][j] = std::complex<double>(real, imag);
        }
    }

    return data;
}


CF_VEC_2D S1_Decoder::_range_compress(
    PACKET_VEC_1D& packets,
    const bool& do_ifft,
    const bool& do_azimuth_fft,
    const std::string& cf32_file
) {
    L0Packet first_packet = packets[0];

    int num_packets = packets.size();
    int num_samples = 2 * packets[0].get_num_quads();

    CF_VEC_2D range_compressed(num_packets, CF_VEC_1D(num_samples));

    std::cout << "Reading Complex Data" << std::endl;

    if (cf32_file != "")
    {
        range_compressed = read_cf32(cf32_file);
        if (range_compressed.size() != packets.size() ||
            range_compressed.front().size() != static_cast<std::size_t>(num_samples))
        {
            throw std::invalid_argument("CF32 dimensions do not match the requested burst");
        }
    }
    else
    {
        #pragma omp parallel for
        for (int i = 0; i < num_packets; i++)
        {
            L0Packet packet = packets[i];
            CF_VEC_1D signal = packet.get_signal();
            range_compressed[i] = signal;
        }
    }

    std::complex<double> sum{};
    std::size_t sample_count = 0;
    for (const auto& row : range_compressed)
    {
        sum += std::accumulate(row.begin(), row.end(), std::complex<double>{});
        sample_count += row.size();
    }
    if (sample_count == 0)
    {
        throw std::invalid_argument("Cannot range compress an empty burst");
    }
    const auto dc_offset = sum / static_cast<double>(sample_count);

    #pragma omp parallel for
    for (int i = 0; i < num_packets; ++i)
    {
        for (auto& sample : range_compressed[i])
        {
            sample -= dc_offset;
        }
    }

    if (_use_eccm)
    {
        char rx_pol = first_packet.get_rx_polarization();
        eccm(range_compressed, 128, 64, _eccm_detection_threshold, _eccm_mitigation_threshold, rx_pol);
    }

    int chirp_len = packets[0].get_replica_chirp_length();
    if (_processing.compensate_instrument_delay && _calibration.sequences.empty())
        throw std::runtime_error("Instrument delay compensation requires valid calibration sequences (" +
                                 _calibration.status + ")");
    pad_radar_data(range_compressed, chirp_len);
    compute_axis_dft_in_place(range_compressed, 0, 1, false);

    std::cout << "Range Compressing" << std::endl;

    CF_VEC_1D ref_chirp = packets[0].get_replica_chirp(_processing.range_alpha);
    CF_VEC_1D reference_function = get_reference_function(ref_chirp);
    if (_processing.compensate_instrument_delay)
    {
        // A delayed echo has phase -2*pi*f*delay. Advance it on the padded
        // grid before cropping, keeping the physical sample coordinates fixed.
        const double fs = first_packet.get_range_sample_rate() * 1e6;
        const double delay = _calibration.delay_s;
        if (std::abs(delay * fs) >= chirp_len)
            throw std::runtime_error("Instrument delay exceeds range padding");
        const auto freq = fftfreq(reference_function.size(), 1.0 / fs);
        for (size_t j = 0; j < freq.size(); ++j)
            reference_function[j] *= std::polar(1.0, 2 * PI * freq[j] * delay);
    }

    for (int i = 0; i < num_packets; i++)
    {
        range_compressed[i] = pulse_compression(range_compressed[i], reference_function);
    }

    if (do_ifft)
    {
        compute_axis_dft_in_place(range_compressed, 0, 1, true);
    }

    fftshift_in_place(range_compressed);
    crop_radar_data(range_compressed, chirp_len);

    if (do_azimuth_fft)
    {
        range_compressed = transpose(range_compressed);
        compute_axis_dft_in_place(range_compressed, 0, 1, false);
        fftshift_in_place(range_compressed);
        range_compressed = transpose(range_compressed);
    }

    return range_compressed;
}


CF_VEC_2D S1_Decoder::_azimuth_compress(PACKET_VEC_1D& packets, int index, const bool& tops_mode, const std::string& cf32_file)
{
    L0Packet first_packet = packets[0];

    int num_packets = packets.size();
    int num_samples = 2 * packets[0].get_num_quads();

    const double pri = first_packet.get_pri() * 1e-6;
    const double prf = 1 / pri;
    const double doppler_bandwidth = _processing.doppler_bandwidth_hz;
    if (tops_mode && !(doppler_bandwidth > 0 && doppler_bandwidth < prf))
        throw std::invalid_argument("Doppler bandwidth must be positive and below the input PRF of "
                                    + std::to_string(prf) + " Hz");

    // Crop the padded pulse in range time, before transforming either mode to Doppler.
    CF_VEC_2D radar_data = _range_compress(packets, true, false, cf32_file);
    const D_VEC_1D slant_ranges = first_packet.get_slant_ranges();
    const double range_rate = first_packet.get_range_sample_rate() * 1e6;
    const double range_spacing = SPEED_OF_LIGHT / (2 * range_rate);
    const D_VEC_1D range_freqs = fftfreq(num_samples, 1.0 / range_rate);

    // Doppler bins share a common aperture reference, not one orbit time per bin.
    const double center_time = first_packet.get_time() + (num_packets / 2) * pri;
    const STATE_VECTOR state = _state_vectors.interpolate(center_time);
    const D_VEC_1D& v = state.velocity;
    const D_VEC_1D vr = get_effective_velocities(_state_vectors, state, center_time, slant_ranges);
    D_VEC_1D az_freqs;
    double dc_rate = 0;
    DopplerPolynomial polynomial{};
    D_VEC_1D doppler_centroid(num_samples);
    D_VEC_1D az_fm_rate(num_samples);
    double df = prf / num_packets;

    if (tops_mode)
    {
        const D_VEC_1D& initial = _state_vectors.velocities[0];
        const double v_norm = std::sqrt(initial[0]*initial[0] + initial[1]*initial[1] + initial[2]*initial[2]);
        dc_rate = get_doppler_centroid_rate(packets, v_norm);

        doppler_centroid = get_doppler_centroid(
            radar_data,
            dc_rate,
            steering_offset_hz(packets, _echo_packets.at(_swath), dc_rate, prf),
            first_packet,
            50,
            &polynomial
        );

        for (int j = 0; j < num_samples; ++j)
            az_fm_rate[j] = -2 * vr[j] * vr[j] / (WAVELENGTH * slant_ranges[j]);

        FrequencyUFRResult unfolded = azimuth_frequency_ufr(radar_data, doppler_centroid, az_fm_rate, dc_rate, prf, doppler_bandwidth);
        radar_data = std::move(unfolded.data);
        az_freqs = std::move(unfolded.frequencies);
        df = unfolded.df;
        num_packets = radar_data.size();
    }
    else
    {
        compute_axis_dft_in_place(radar_data, 0, 0, false);
        az_freqs = fftfreq(num_packets, pri);
    }

    fftw_plan forward_plan = fftw_plan_dft_1d(
        radar_data[0].size(),
        reinterpret_cast<fftw_complex*>(radar_data[0].data()),
        reinterpret_cast<fftw_complex*>(radar_data[0].data()),
        FFTW_FORWARD,
        FFTW_ESTIMATE
    );

    fftw_plan inverse_plan = fftw_plan_dft_1d(
        radar_data[0].size(),
        reinterpret_cast<fftw_complex*>(radar_data[0].data()),
        reinterpret_cast<fftw_complex*>(radar_data[0].data()),
        FFTW_BACKWARD,
        FFTW_ESTIMATE
    ); 

    std::cout << "Azimuth Compressing" << std::endl;

    const D_VEC_1D time_corrections = first_packet.get_timing_corrections();
    const double ref_range = slant_ranges[num_samples / 2];

    D_VEC_1D gain(num_samples);
    for (int j = 0; j < num_samples; ++j)
    {
        gain[j] = std::sqrt(std::pow(ref_range / slant_ranges[j], 3.0));
    }

    #pragma omp parallel for
    for (int i = 0; i < num_packets; ++i)
    {
        auto& range_line = radar_data[i];
        auto range_line_copy = range_line;
        auto* buffer = reinterpret_cast<fftw_complex*>(range_line.data());
        fftw_execute_dft(forward_plan, buffer, buffer);
        const auto rcmc_factors = apply_secondary_range_compression(range_line, vr, slant_ranges, range_freqs, az_freqs[i]);
        fftw_execute_dft(inverse_plan, buffer, buffer);

        for (int j = 0; j < num_samples; ++j)
            range_line[j] /= gain[j];

        apply_range_cell_migration_correction(range_line, slant_ranges, range_spacing, rcmc_factors);

        // Stripmap data stay in FFT order. Center only the taper's index.
        const int window_bin = (i + num_packets / 2) % num_packets;
        const double alpha = _processing.azimuth_alpha;
        const double window = tops_mode || alpha == 1 || num_packets == 1 ? 1.0 :
            alpha - (1 - alpha) * std::cos(2 * PI * window_bin / (num_packets - 1));
        for (int j = 0; j < num_samples; j++)
        {
            double rcmc_factor = rcmc_factors[j];
            double slant_range = slant_ranges[j];

            std::complex<double> time_correction = std::exp( 2.0 * I * PI * az_freqs[i] * time_corrections[j] );
            std::complex<double> az_filter = std::exp(4.0 * I * PI * slant_range * (rcmc_factor - 1.0) / WAVELENGTH);

            range_line[j] *= az_filter * time_correction * window;
        }        
    }

    fftw_destroy_plan(forward_plan);
    fftw_destroy_plan(inverse_plan);

    compute_axis_dft_in_place(radar_data, 0, 0, true);

    FocusedTimeGrid focus{};
    if (tops_mode)
    {
        radar_data = azimuth_time_ufr(
            radar_data, doppler_centroid, az_fm_rate, dc_rate, prf, doppler_bandwidth, df, &focus, _processing.azimuth_alpha);
    }
    _record_grid(first_packet, index, radar_data.size(), Level::Azimuth);
    const double center_speed = vr[num_samples / 2];
    const double line_rate = tops_mode ? focus.sampling_rate_hz : prf;
    const double spacing = center_speed * center_speed / (std::hypot(v[0], v[1], v[2]) * line_rate);
    if (std::isfinite(spacing) && spacing > 0)
        _grids.back().azimuth_spacing_m = spacing;
    if (tops_mode)
    {
        _grids.back().focus = focus;
        _grids.back().doppler = polynomial;
        _grids.back().input_rows = packets.size();
        _grids.back().doppler_bandwidth_hz = doppler_bandwidth;
    }
    if (!_processing.radiometric_profile.empty())
        _apply_radiometry(radar_data);
    return radar_data;
}
