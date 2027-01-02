#include <filesystem>
#include <nlohmann/json.hpp>
#include <fstream>
#include "tiff.h"
#include "tiffio.h"
#include "signal_processing.h"
#include "image_formation.h"
#include "image_write.h"
#include "cli.h"
#include "packet.h"


// Measure drift relative to the first valid reconstructed replica. The
// instrument model supplies the nominal gain in the processor's convention.
static void calibration_power(const std::string& filename)
{
    auto packets = get_packets(filename, 0);
    const auto cal = estimate_calibration(packets);
    if (cal.sequences.size() < 2)
        throw std::runtime_error("Need at least two complete IW VV calibration sequences");
    nlohmann::json result;
    result["source_file"] = std::filesystem::path(filename).filename().string();
    result["method"] = cal.method;
    const auto& first = cal.sequences.front().replica;
    for (const auto& seq : cal.sequences)
    {
        std::complex<double> cross{};
        for (size_t j = 0; j < first.size(); ++j)
            cross += seq.replica.at(j) * std::conj(first[j]);
        result["measurements"].push_back({seq.first_pri, std::abs(cross)});
    }
    for (const auto& swath : IW_SWATHS)
    {
        auto bursts = get_packets_in_bursts(packets, swath);
        for (const auto& burst : bursts)
        {
            const auto& p = burst.at(burst.size()/2);
            result["bursts"][swath].push_back({
                {"pri", p.secondary_header("pri_count")},
                {"rx_gain_db", p.get_rx_gain()},
                {"chirp_length", p.get_replica_chirp_length()},
                {"time", burst.front().secondary_header("coarse_time")}
            });
        }
    }
    std::cout << result.dump() << std::endl;
}


struct WriteOptions
{
    ProcessingOptions processing;
    std::unordered_map<std::string, bool> scaling = {
        {"--norm", false}, {"--norm_log", false}, {"--mag", false},
        {"--real", false}, {"--imag", false}
    };
};

// Keep only positional arguments for the existing command validators.
static WriteOptions parse_write_options(int argc, char* argv[])
{
    WriteOptions options;
    auto& p = options.processing;
    int next = 2;
    for (int i = 2; i < argc; ++i)
    {
        const std::string arg = argv[i];
        if (arg == "--")
        {
            while (++i < argc) argv[next++] = argv[i];
            break;
        }
        if (!arg.starts_with("--"))
        {
            argv[next++] = argv[i];
            continue;
        }
        if (options.scaling.contains(arg))
        {
            options.scaling[arg] = true;
            continue;
        }
        const auto eq = arg.find('=');
        const auto key = arg.substr(0, eq);
        auto number = [&]() {
            if (eq == std::string::npos && ++i >= argc)
                throw std::invalid_argument("Missing value for " + key);
            const std::string value = eq == std::string::npos ? argv[i] : arg.substr(eq + 1);
            size_t used = 0;
            double parsed;
            try { parsed = std::stod(value, &used); }
            catch (const std::exception&) { used = 0; }
            if (!used || used != value.size() || !std::isfinite(parsed))
                throw std::invalid_argument("Expected a finite number for " + key);
            return parsed;
        };
        if (arg == "--compensate-instrument-delay") p.compensate_instrument_delay = true;
        else if (arg == "--no-range-window") p.range_alpha = 1;
        else if (arg == "--no-azimuth-window") p.azimuth_alpha = 1;
        else if (key == "--range-window" || key == "--azimuth-window")
        {
            const double alpha = number();
            if (alpha < 0.5 || alpha > 1)
                throw std::invalid_argument(key + " coefficient must be between 0.5 and 1");
            if (key == "--range-window") p.range_alpha = alpha;
            else p.azimuth_alpha = alpha;
        }
        else if (key == "--radiometric-profile")
        {
            if (eq == std::string::npos && ++i >= argc)
                throw std::invalid_argument("Missing calibration profile");
            p.radiometric_profile = eq == std::string::npos ? argv[i] : arg.substr(eq + 1);
            if (p.radiometric_profile.empty())
                throw std::invalid_argument("Empty calibration profile");
        }
        else if (key == "--doppler-bandwidth")
        {
            p.doppler_bandwidth_hz = number();
            if (p.doppler_bandwidth_hz <= 0)
                throw std::invalid_argument("Doppler bandwidth must be positive (Hz)");
        }
        else throw std::invalid_argument("Unknown option " + arg);
    }
    argv[next] = nullptr;
    return options;
}

void spectrogram_command(char *argv[], const WriteOptions& options)
{
    STRING_VEC_1D args  = {"swath", "burst_num", "azimuth_line", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "int", "path", "string"};
    validate_args("burst", args, types, argv);

    std::string swath    = std::string(argv[2]);
    int burst_num        = std::stoi(argv[3]);
    int azimuth_line     = std::stoi(argv[4]);
    std::string in_path  = std::string(argv[5]);
    std::string out_path = std::string(argv[6]);
    std::string scaling  = parse_scaling_mode(options.scaling);

    write_spectrogram(in_path, out_path, swath, burst_num, azimuth_line, scaling);
}


void burst_command(char *argv[], const WriteOptions& options)
{
    STRING_VEC_1D args  = {"swath", "burst_num", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "path", "string"};
    validate_args("burst", args, types, argv);

    std::string swath    = std::string(argv[2]);
    int burst_num        = std::stoi(argv[3]);
    std::string in_path  = std::string(argv[4]);
    std::string out_path = std::string(argv[5]);
    std::string scaling  = parse_scaling_mode(options.scaling);

    write_burst(in_path, out_path, swath, burst_num, scaling);
}


void swath_command(char *argv[], const WriteOptions& options)
{
    STRING_VEC_1D args  = {"swath", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "path", "string"};
    validate_args("swath", args, types, argv);

    std::string swath    = std::string(argv[2]);
    std::string in_path  = std::string(argv[3]);
    std::string out_path = std::string(argv[4]);
    std::string scaling  = parse_scaling_mode(options.scaling);

    write_swath(in_path, out_path, swath, scaling);
}


void range_compressed_burst_command(char *argv[], const WriteOptions& options)
{
    STRING_VEC_1D args  = {"swath", "burst_num", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "path", "string"};
    validate_args("range_compressed_burst", args, types, argv);

    std::string swath    = std::string(argv[2]);
    int burst_num        = std::stoi(argv[3]);
    std::string in_path  = std::string(argv[4]);
    std::string out_path = std::string(argv[5]);
    std::string scaling  = parse_scaling_mode(options.scaling);

    write_range_compressed_burst(in_path, out_path, swath, burst_num, scaling, options.processing);
}


void range_compressed_swath_command(char *argv[], const WriteOptions& options)
{
    STRING_VEC_1D args  = {"swath", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "path", "string"};
    validate_args("range_compressed_swath", args, types, argv);

    std::string swath    = std::string(argv[2]);
    std::string in_path  = std::string(argv[3]);
    std::string out_path = std::string(argv[4]);
    std::string scaling  = parse_scaling_mode(options.scaling);

    write_range_compressed_swath(in_path, out_path, swath, scaling, options.processing);
}


void range_doppler_burst_command(char *argv[], const WriteOptions& options)
{
    STRING_VEC_1D args  = {"swath", "burst_num", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "path", "string"};
    validate_args("range_compressed_burst", args, types, argv);

    std::string swath    = std::string(argv[2]);
    int burst_num        = std::stoi(argv[3]);
    std::string in_path  = std::string(argv[4]);
    std::string out_path = std::string(argv[5]);
    std::string scaling  = parse_scaling_mode(options.scaling);

    write_range_doppler_burst(in_path, out_path, swath, burst_num, scaling, options.processing);
}


void range_doppler_swath_command(char *argv[], const WriteOptions& options)
{
    STRING_VEC_1D args  = {"swath", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "path", "string"};
    validate_args("range_compressed_swath", args, types, argv);

    std::string swath    = std::string(argv[2]);
    std::string in_path  = std::string(argv[3]);
    std::string out_path = std::string(argv[4]);
    std::string scaling  = parse_scaling_mode(options.scaling);

    write_range_doppler_swath(in_path, out_path, swath, scaling, options.processing);
}


void azimuth_compressed_burst_command(char *argv[], const WriteOptions& options)
{
    STRING_VEC_1D args  = {"swath", "burst_num", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "path", "string"};
    validate_args("azimuth_compressed_burst", args, types, argv);

    std::string swath    = std::string(argv[2]);
    int burst_num        = std::stoi(argv[3]);
    std::string in_path  = std::string(argv[4]);
    std::string out_path = std::string(argv[5]);
    std::string scaling  = parse_scaling_mode(options.scaling);

    write_azimuth_compressed_burst(in_path, out_path, swath, burst_num, scaling, options.processing);
}


void azimuth_compressed_swath_command(char *argv[], const WriteOptions& options)
{
    STRING_VEC_1D args  = {"swath", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "path", "string"};
    validate_args("azimuth_compressed_swath", args, types, argv);

    std::string swath    = std::string(argv[2]);
    std::string in_path  = std::string(argv[3]);
    std::string out_path = std::string(argv[4]);
    std::string scaling  = parse_scaling_mode(options.scaling);

    write_azimuth_compressed_swath(in_path, out_path, swath, scaling, options.processing);
}


void azimuth_compressed_burst_eccm_command(char *argv[], const WriteOptions& options)
{
    STRING_VEC_1D args  = {"swath", "burst_num", "detection_threshold", "masking_threshold", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "int", "int", "path", "string"};
    validate_args("azimuth_compressed_burst", args, types, argv);

    std::string swath        = std::string(argv[2]);
    int burst_num            = std::stoi(argv[3]);
    int detection_threshold  = std::stoi(argv[4]);
    int mitigation_threshold = std::stoi(argv[5]);
    std::string in_path      = std::string(argv[6]);
    std::string out_path     = std::string(argv[7]);
    std::string scaling      = parse_scaling_mode(options.scaling);

    write_azimuth_compressed_burst_eccm(in_path, out_path, swath, burst_num, detection_threshold, mitigation_threshold, scaling, options.processing);
}


void azimuth_compressed_swath_eccm_command(char *argv[], const WriteOptions& options)
{
    STRING_VEC_1D args  = {"swath", "detection_threshold", "masking_threshold", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "int", "path", "string"};
    validate_args("azimuth_compressed_swath", args, types, argv);

    std::string swath        = std::string(argv[2]);
    int detection_threshold  = std::stoi(argv[3]);
    int mitigation_threshold = std::stoi(argv[4]);
    std::string in_path      = std::string(argv[5]);
    std::string out_path     = std::string(argv[6]);
    std::string scaling      = parse_scaling_mode(options.scaling);

    write_azimuth_compressed_swath_eccm(in_path, out_path, swath, detection_threshold, mitigation_threshold, scaling, options.processing);
}


std::string add_dims_to_path(const std::string& path, int rows, int cols)
{
    const std::filesystem::path p(path);

    return (p.parent_path() / std::format(
        "{}_{}_{}{}",
        p.stem().string(),
        rows,
        cols,
        p.extension().string()
    )).string();
}


using MetadataWriter = void (S1_Decoder::*)(const std::string&) const;

static void save_cf32(const CF_VEC_2D& data, const std::string& output,
                      const S1_Decoder& decoder, MetadataWriter write_metadata)
{
    if (data.empty()) throw std::runtime_error("No output rows to save");
    std::size_t cols = 0;
    for (const auto& row : data) cols = std::max(cols, row.size());
    if (!cols) throw std::runtime_error("No output samples to save");

    const auto path = add_dims_to_path(output, data.size(), cols);
    const auto metadata = std::filesystem::path(path).replace_extension(".json").string();
    if (metadata == path) throw std::invalid_argument("CF32 output cannot use the .json extension");

    std::cout << "Num Rows: " << data.size() << "\nNum Cols: " << cols << std::endl;
    std::ofstream file(path, std::ios::binary);
    if (!file) throw std::runtime_error("Unable to open " + path);

    // Keep a rectangular file even when raw blocks have different range widths.
    std::vector<std::complex<float>> buffer(cols);
    const std::size_t interval = std::max<std::size_t>(1, data.size() / 20);
    std::size_t written = 0;
    for (const auto& row : data)
    {
        std::copy(row.begin(), row.end(), buffer.begin());
        std::fill(buffer.begin() + row.size(), buffer.end(), std::complex<float>{});
        file.write(reinterpret_cast<const char*>(buffer.data()), cols * sizeof(buffer.front()));
        if (!file) break;
        ++written;
        if (written % interval == 0 || written == data.size())
            std::cout << "Writing CF32 " << written << " of " << data.size() << std::endl;
    }
    file.close();
    if (!file) throw std::runtime_error("Failed to write " + path);

    (decoder.*write_metadata)(metadata);
    std::cout << "Metadata saved to " << metadata << ".\n"
              << "Data successfully saved to " << path << "." << std::endl;
}


void save_burst_as_cf32_command(char *argv[], const WriteOptions& options)
{
    STRING_VEC_1D args  = {"swath", "burst_num", "processing_level", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "string", "path", "string"};
    validate_args("save_burst_as_cf32", args, types, argv);

    std::string swath    = std::string(argv[2]);
    int burst_num        = std::stoi(argv[3]);
    std::string proc     = std::string(argv[4]);
    std::string in_path  = std::string(argv[5]);
    std::string out_path = std::string(argv[6]);

    std::transform(proc.begin(), proc.end(), proc.begin(), ::tolower);

    if (!options.processing.radiometric_profile.empty() && proc != "azimuth_compressed")
        throw std::invalid_argument("Radiometry requires azimuth_compressed data");
    S1_Decoder s1(in_path, options.processing);
    CF_VEC_2D data;
    MetadataWriter write_metadata;

    if (proc == "raw")
    {
        write_metadata = &S1_Decoder::write_raw_metadata;
        data = s1.get_burst(swath, burst_num);
    }
    else if (proc == "range_compressed")
    {
        write_metadata = &S1_Decoder::write_range_compression_metadata;
        data = s1.get_range_compressed_burst(swath, burst_num);
    }
    else if (proc == "range_doppler")
    {
        write_metadata = &S1_Decoder::write_range_doppler_metadata;
        data = s1.get_range_compressed_burst(swath, burst_num, true);
    }
    else if (proc == "azimuth_compressed")
    {
        write_metadata = &S1_Decoder::write_azimuth_compression_metadata;
        data = s1.get_azimuth_compressed_burst(swath, burst_num);
    }
    else
    {
        throw std::invalid_argument(
            "Invalid processing_level. Options are raw, range_compressed, range_doppler, or azimuth_compressed."
        );
    }

    save_cf32(data, out_path, s1, write_metadata);
}


void save_swath_as_cf32_command(char *argv[], const WriteOptions& options)
{
    STRING_VEC_1D args  = {"swath", "processing_level", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "string", "path", "string"};
    validate_args("save_swath_as_cf32", args, types, argv);

    std::string swath    = std::string(argv[2]);
    std::string proc     = std::string(argv[3]);
    std::string in_path  = std::string(argv[4]);
    std::string out_path = std::string(argv[5]);

    std::transform(proc.begin(), proc.end(), proc.begin(), ::tolower);

    if (!options.processing.radiometric_profile.empty() && proc != "azimuth_compressed")
        throw std::invalid_argument("Radiometry requires azimuth_compressed data");
    S1_Decoder s1(in_path, options.processing);
    CF_VEC_2D data;
    MetadataWriter write_metadata;

    if (proc == "raw")
    {
        write_metadata = &S1_Decoder::write_raw_metadata;
        data = s1.get_swath(swath);
    }
    else if (proc == "range_compressed")
    {
        write_metadata = &S1_Decoder::write_range_compression_metadata;
        data = s1.get_range_compressed_swath(swath);
    }
    else if (proc == "range_doppler")
    {
        write_metadata = &S1_Decoder::write_range_doppler_metadata;
        data = s1.get_range_compressed_swath(swath, true);
    }
    else if (proc == "azimuth_compressed")
    {
        write_metadata = &S1_Decoder::write_azimuth_compression_metadata;
        data = s1.get_azimuth_compressed_swath(swath);
    }
    else
    {
        throw std::invalid_argument(
            "Invalid processing_level. Options are raw, range_compressed, range_doppler, or azimuth_compressed."
        );
    }

    save_cf32(data, out_path, s1, write_metadata);
}


void from_cf32_command(char *argv[], const WriteOptions& options)
{
    STRING_VEC_1D args  = {"swath", "burst_num", "in_path", "cf32_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "path", "path", "string"};
    validate_args("from_cf32", args, types, argv);

    std::string swath     = std::string(argv[2]);
    int burst_num         = std::stoi(argv[3]);
    std::string in_path   = std::string(argv[4]);
    std::string cf32_path = std::string(argv[5]);
    std::string out_path  = std::string(argv[6]);
    std::string scaling  = parse_scaling_mode(options.scaling);

    S1_Decoder s1(in_path, options.processing);
    CF_VEC_2D data = s1.get_azimuth_compressed_burst(swath, burst_num, cf32_path);

    write_tif(data, out_path, scaling);
}


int main(int argc, char* argv[])
try
{
    STRING_VEC_1D help_strings = {
        "spectrogram [swath] [burst_num] [azimuth_line] [in_path] [out_path]",
        "burst [swath] [burst_num] [in_path] [out_path]",
        "swath [swath] [in_path] [out_path]",
        "range_compressed_burst [swath] [burst_num] [in_path] [out_path]",
        "range_compressed_swath [swath] [in_path] [out_path]",
        "range_doppler_burst [swath] [burst_num] [in_path] [out_path]",
        "range_doppler_swath [swath] [in_path] [out_path]",
        "azimuth_compressed_burst [swath] [burst_num] [in_path] [out_path]",
        "azimuth_compressed_swath [swath] [in_path] [out_path]",
        "azimuth_compressed_burst_eccm [swath] [burst_num] [detection_threshold] [mitigation_threshold] [in_path] [out_path]",
        "azimuth_compressed_swath_eccm [swath] [detection_threshold] [mitigation_threshold] [in_path] [out_path]",
        "save_burst_as_cf32 [swath] [burst_num] [processing_level] [in_path] [out_path]",
        "save_swath_as_cf32 [swath] [processing_level] [in_path] [out_path]",
        "from_cf32 [swath] [burst_num] [raw_path] [cf32_path] [out_path]",
        "Scaling Options: [--norm_log|--norm|--mag|--real|--imag]",
        "calibration_power [in_path] (write IW VV replica measurements to stdout)",
        "Focused CF32: --radiometric-profile PROFILE.json (IW sigma0)",
        "Optional range correction: --compensate-instrument-delay (off by default)",
        "Range compression: --range-window ALPHA | --no-range-window",
        "Azimuth compression: --azimuth-window ALPHA | --no-azimuth-window",
        "Defaults: range 0.65, azimuth 0.80. Use 0.5 for Hann, 0.54 for Hamming or 1 for no taper.",
        "TOPSAR azimuth compression: --doppler-bandwidth HZ (default 330, below input PRF)"
    };

    if(argv[1] == NULL) 
    {
        std::cout << "Please enter a command:" << std::endl;
        print_help(help_strings);
        return 1;
    }

    std::string command = std::string(argv[1]);

    const auto options = parse_write_options(argc, argv);
    if (!options.processing.radiometric_profile.empty() &&
        command != "save_burst_as_cf32" && command != "save_swath_as_cf32")
        throw std::invalid_argument("Use --radiometric-profile with focused CF32 output");

    if (command == "calibration_power")
    {
        if (argc != 3) throw std::invalid_argument("Expected one Level-0 file");
        calibration_power(argv[2]);
    }
    else if (command == "burst")                         burst_command(&(argv[0]), options);
    else if (command == "swath")                         swath_command(&(argv[0]), options);
    else if (command == "spectrogram")                   spectrogram_command(&(argv[0]), options);
    else if (command == "range_compressed_burst")        range_compressed_burst_command(&(argv[0]), options);
    else if (command == "range_compressed_swath")        range_compressed_swath_command(&(argv[0]), options);
    else if (command == "range_doppler_burst")           range_doppler_burst_command(&(argv[0]), options);
    else if (command == "range_doppler_swath")           range_doppler_swath_command(&(argv[0]), options);
    else if (command == "azimuth_compressed_burst")      azimuth_compressed_burst_command(&(argv[0]), options);
    else if (command == "azimuth_compressed_swath")      azimuth_compressed_swath_command(&(argv[0]), options);
    else if (command == "azimuth_compressed_burst_eccm") azimuth_compressed_burst_eccm_command(&(argv[0]), options);
    else if (command == "azimuth_compressed_swath_eccm") azimuth_compressed_swath_eccm_command(&(argv[0]), options);
    else if (command == "save_burst_as_cf32")            save_burst_as_cf32_command(&(argv[0]), options);
    else if (command == "save_swath_as_cf32")            save_swath_as_cf32_command(&(argv[0]), options);
    else if (command == "from_cf32")                     from_cf32_command(&(argv[0]), options);
    else if (command == "help" || command == "--help" || command == "-h")
    {
        print_help(help_strings);
    }
    else
    {
        std::cout << command << " is not a valid command." << std::endl;
    }

    return 0;
}
catch (const std::exception& error)
{
    std::cerr << "Error: " << error.what() << std::endl;
    return 1;
}
