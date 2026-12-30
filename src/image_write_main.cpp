#include <filesystem>
#include <fstream>
#include "tiff.h"
#include "tiffio.h"
#include "signal_processing.h"
#include "image_formation.h"
#include "image_write.h"
#include "cli.h"
#include "packet.h"


void spectrogram_command(char *argv[], std::unordered_map<std::string, bool>& options)
{
    STRING_VEC_1D args  = {"swath", "burst_num", "azimuth_line", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "int", "path", "string"};
    validate_args("burst", args, types, argv);

    std::string swath    = std::string(argv[2]);
    int burst_num        = std::stoi(argv[3]);
    int azimuth_line     = std::stoi(argv[4]);
    std::string in_path  = std::string(argv[5]);
    std::string out_path = std::string(argv[6]);
    std::string scaling  = parse_scaling_mode(options);

    write_spectrogram(in_path, out_path, swath, burst_num, azimuth_line, scaling);
}


void burst_command(char *argv[], std::unordered_map<std::string, bool>& options)
{
    STRING_VEC_1D args  = {"swath", "burst_num", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "path", "string"};
    validate_args("burst", args, types, argv);

    std::string swath    = std::string(argv[2]);
    int burst_num        = std::stoi(argv[3]);
    std::string in_path  = std::string(argv[4]);
    std::string out_path = std::string(argv[5]);
    std::string scaling  = parse_scaling_mode(options);

    write_burst(in_path, out_path, swath, burst_num, scaling);
}


void swath_command(char *argv[], std::unordered_map<std::string, bool>& options)
{
    STRING_VEC_1D args  = {"swath", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "path", "string"};
    validate_args("swath", args, types, argv);

    std::string swath    = std::string(argv[2]);
    std::string in_path  = std::string(argv[3]);
    std::string out_path = std::string(argv[4]);
    std::string scaling  = parse_scaling_mode(options);

    write_swath(in_path, out_path, swath, scaling);
}


void range_compressed_burst_command(char *argv[], std::unordered_map<std::string, bool>& options)
{
    STRING_VEC_1D args  = {"swath", "burst_num", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "path", "string"};
    validate_args("range_compressed_burst", args, types, argv);

    std::string swath    = std::string(argv[2]);
    int burst_num        = std::stoi(argv[3]);
    std::string in_path  = std::string(argv[4]);
    std::string out_path = std::string(argv[5]);
    std::string scaling  = parse_scaling_mode(options);

    write_range_compressed_burst(in_path, out_path, swath, burst_num, scaling);
}


void range_compressed_swath_command(char *argv[], std::unordered_map<std::string, bool>& options)
{
    STRING_VEC_1D args  = {"swath", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "path", "string"};
    validate_args("range_compressed_swath", args, types, argv);

    std::string swath    = std::string(argv[2]);
    std::string in_path  = std::string(argv[3]);
    std::string out_path = std::string(argv[4]);
    std::string scaling  = parse_scaling_mode(options);

    write_range_compressed_swath(in_path, out_path, swath, scaling);
}


void range_doppler_burst_command(char *argv[], std::unordered_map<std::string, bool>& options)
{
    STRING_VEC_1D args  = {"swath", "burst_num", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "path", "string"};
    validate_args("range_compressed_burst", args, types, argv);

    std::string swath    = std::string(argv[2]);
    int burst_num        = std::stoi(argv[3]);
    std::string in_path  = std::string(argv[4]);
    std::string out_path = std::string(argv[5]);
    std::string scaling  = parse_scaling_mode(options);

    write_range_doppler_burst(in_path, out_path, swath, burst_num, scaling);
}


void range_doppler_swath_command(char *argv[], std::unordered_map<std::string, bool>& options)
{
    STRING_VEC_1D args  = {"swath", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "path", "string"};
    validate_args("range_compressed_swath", args, types, argv);

    std::string swath    = std::string(argv[2]);
    std::string in_path  = std::string(argv[3]);
    std::string out_path = std::string(argv[4]);
    std::string scaling  = parse_scaling_mode(options);

    write_range_doppler_swath(in_path, out_path, swath, scaling);
}


void azimuth_compressed_burst_command(char *argv[], std::unordered_map<std::string, bool>& options)
{
    STRING_VEC_1D args  = {"swath", "burst_num", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "path", "string"};
    validate_args("azimuth_compressed_burst", args, types, argv);

    std::string swath    = std::string(argv[2]);
    int burst_num        = std::stoi(argv[3]);
    std::string in_path  = std::string(argv[4]);
    std::string out_path = std::string(argv[5]);
    std::string scaling  = parse_scaling_mode(options);

    write_azimuth_compressed_burst(in_path, out_path, swath, burst_num, scaling);
}


void azimuth_compressed_swath_command(char *argv[], std::unordered_map<std::string, bool>& options)
{
    STRING_VEC_1D args  = {"swath", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "path", "string"};
    validate_args("azimuth_compressed_swath", args, types, argv);

    std::string swath    = std::string(argv[2]);
    std::string in_path  = std::string(argv[3]);
    std::string out_path = std::string(argv[4]);
    std::string scaling  = parse_scaling_mode(options);

    write_azimuth_compressed_swath(in_path, out_path, swath, scaling);
}


void azimuth_compressed_burst_eccm_command(char *argv[], std::unordered_map<std::string, bool>& options)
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
    std::string scaling      = parse_scaling_mode(options);

    write_azimuth_compressed_burst_eccm(in_path, out_path, swath, burst_num, detection_threshold, mitigation_threshold, scaling);
}


void azimuth_compressed_swath_eccm_command(char *argv[], std::unordered_map<std::string, bool>& options)
{
    STRING_VEC_1D args  = {"swath", "detection_threshold", "masking_threshold", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "int", "path", "string"};
    validate_args("azimuth_compressed_swath", args, types, argv);

    std::string swath        = std::string(argv[2]);
    int detection_threshold  = std::stoi(argv[3]);
    int mitigation_threshold = std::stoi(argv[4]);
    std::string in_path      = std::string(argv[5]);
    std::string out_path     = std::string(argv[6]);
    std::string scaling      = parse_scaling_mode(options);

    write_azimuth_compressed_swath_eccm(in_path, out_path, swath, detection_threshold, mitigation_threshold, scaling);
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
    for (const auto& row : data)
    {
        std::copy(row.begin(), row.end(), buffer.begin());
        std::fill(buffer.begin() + row.size(), buffer.end(), std::complex<float>{});
        file.write(reinterpret_cast<const char*>(buffer.data()), cols * sizeof(buffer.front()));
        if (!file) break;
    }
    file.close();
    if (!file) throw std::runtime_error("Failed to write " + path);

    (decoder.*write_metadata)(metadata);
    std::cout << "Metadata saved to " << metadata << ".\n"
              << "Data successfully saved to " << path << "." << std::endl;
}


void save_burst_as_cf32_command(char *argv[], std::unordered_map<std::string, bool>& options)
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

    S1_Decoder s1(in_path);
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


void save_swath_as_cf32_command(char *argv[], std::unordered_map<std::string, bool>& options)
{
    STRING_VEC_1D args  = {"swath", "processing_level", "in_path", "out_path"};
    STRING_VEC_1D types = {"string", "string", "path", "string"};
    validate_args("save_swath_as_cf32", args, types, argv);

    std::string swath    = std::string(argv[2]);
    std::string proc     = std::string(argv[3]);
    std::string in_path  = std::string(argv[4]);
    std::string out_path = std::string(argv[5]);

    std::transform(proc.begin(), proc.end(), proc.begin(), ::tolower);

    S1_Decoder s1(in_path);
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


void from_cf32_command(char *argv[], std::unordered_map<std::string, bool>& options)
{
    STRING_VEC_1D args  = {"swath", "burst_num", "in_path", "cf32_path", "out_path"};
    STRING_VEC_1D types = {"string", "int", "path", "path", "string"};
    validate_args("from_cf32", args, types, argv);

    std::string swath     = std::string(argv[2]);
    int burst_num         = std::stoi(argv[3]);
    std::string in_path   = std::string(argv[4]);
    std::string cf32_path = std::string(argv[5]);
    std::string out_path  = std::string(argv[6]);
    std::string scaling  = parse_scaling_mode(options);

    S1_Decoder s1(in_path);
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
        "Scaling Options: [--norm_log|--norm|--mag|--real|--imag]"
    };

    if(argv[1] == NULL) 
    {
        std::cout << "Please enter a command:" << std::endl;
        print_help(help_strings);
        return 1;
    }

    std::string command = std::string(argv[1]);

    std::unordered_map<std::string, bool> options = {
        {"--norm",     false},
        {"--norm_log", false},
        {"--mag",      false},
        {"--real",     false},
        {"--imag",     false}
    };
    options = parse_options(options, argv, 2);

    if      (command == "burst")                         burst_command(&(argv[0]), options);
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
