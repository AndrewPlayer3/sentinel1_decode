#include "image_formation.h"
#include <stdexcept>



CF_VEC_1D get_reference_function(const CF_VEC_1D& replica_chirp)
{
    CF_VEC_1D reference = replica_chirp;
    D_VEC_1D norm = magnitude_1d(replica_chirp);

    double norm_size = norm.size();
    std::for_each(
        norm.begin(), norm.end(),
            [norm_size](double& n) { n *= n / norm_size; }
    );
    double energy = std::accumulate(norm.begin(), norm.end(), 0.0);

    compute_1d_dft_in_place(reference, 0, false);
    conjugate_in_place(reference);

    std::for_each(
         reference.begin(), reference.end(),
            [energy](std::complex<double>& n) { n /= energy; }
    );

    return reference;
}


CF_VEC_1D pulse_compression(
    const CF_VEC_1D& signal,
    const CF_VEC_1D& reference
) {
    int num_samples = signal.size();

    CF_VEC_1D signal_ = signal;

    std::transform(
        reference.begin(), reference.end(),
            signal_.begin(), signal_.begin(),
                [] (const std::complex<double>& n, std::complex<double>& r) { return n * r;}
    );

    return CF_VEC_1D(signal_.begin(), signal_.begin() + num_samples);
}


std::pair<PACKET_VEC_2D, int> get_azimuth_blocks(PACKET_VEC_1D& packets)
{
    if (packets.empty()) {
        return {PACKET_VEC_2D{}, 0};
    }

    PACKET_VEC_2D azimuth_blocks;
    azimuth_blocks.reserve(packets.size());

    PACKET_VEC_1D current_block;
    current_block.reserve(packets.size());

    int previous_size = 2 * packets.front().get_num_quads();
    int max_size      = previous_size;

    for (const L0Packet& packet : packets)
    {
        int size = 2 * packet.get_num_quads();

        if (size != previous_size && !current_block.empty())
        {
            azimuth_blocks.emplace_back(std::move(current_block));
            current_block.clear();
            previous_size = size;
        }

        if (size > max_size) {
            max_size = size;
        }

        current_block.push_back(packet);
    }

    if (!current_block.empty()) {
        azimuth_blocks.emplace_back(std::move(current_block));
    }

    return {std::move(azimuth_blocks), max_size};
}


namespace {
int wrap_bin(int k, int n)
{
    const int rem = k % n;
    return rem < 0 ? rem + n : rem;
}

void lowpass(CF_VEC_2D& rows, const D_VEC_1D& widths, double spacing, int offset)
{
    const int m = rows.front().size();
    compute_axis_dft_in_place(rows, 0, 1, false);
    #pragma omp parallel for
    for (int r = 0; r < static_cast<int>(rows.size()); ++r)
        for (int j = 0; j < m; ++j)
            if (std::min(j, m - j) * spacing > widths[offset + r] / 2)
                rows[r][j] = 0.0;
    compute_axis_dft_in_place(rows, 0, 1, true);
}

void check_grid(const CF_VEC_2D& data, const D_VEC_1D& dc, const D_VEC_1D& ka,
                double ks, double prf, double bd)
{
    if (data.size() < 3 || dc.empty() || ka.size() != dc.size() ||
        !(ks > 0 && prf > 0 && bd > 0 && bd < prf) ||
        !std::isfinite(ks) || !std::isfinite(prf))
        throw std::invalid_argument("Invalid TOPS grid or steering rate (expected dc_rate < 0)");
    for (const auto& row : data)
        if (row.size() != dc.size())
            throw std::invalid_argument("UFR range dimensions disagree");
    for (size_t r = 0; r < dc.size(); ++r)
        if (!std::isfinite(dc[r]) || !std::isfinite(ka[r]) || ka[r] >= 0)
            throw std::invalid_argument("Expected finite centroid and negative azimuth FM rate");
}
}


FrequencyUFRResult azimuth_frequency_ufr(
    CF_VEC_2D& data, const D_VEC_1D& dc, const D_VEC_1D& ka,
    double dc_rate, double prf, double bd)
{
    const double ks = -dc_rate;
    check_grid(data, dc, ka, ks, prf, bd);
    const int n = data.size(), nr = dc.size();
    const double df = prf / n;
    const double tb = n / prf;

    D_VEC_1D widths(nr);
    double lo = INFINITY, hi = -INFINITY;
    for (int r = 0; r < nr; ++r)
    {
        const double b = bd;
        const double td = -b / ka[r];
        widths[r] = td * (ks - ka[r]) / ks;  // seconds

        const double nominal_bs = ks * (tb - td) + b;
        const double required_bs = 2.0 * b + std::abs(ka[r]) * (TARGET_DURATION - tb);
        const double max_bs = ks * tb + prf;
        const double bs = std::min(max_bs, std::max(nominal_bs, required_bs));

        if (!(bs > b)) throw std::invalid_argument("Burst shorter than target aperture");
        lo = std::min(lo, dc[r] - bs / 2);
        hi = std::max(hi, dc[r] + bs / 2);
    }

    const int first = std::floor(lo / df);
    const int last = std::ceil(hi / df);
    const int base = n * static_cast<int>(std::floor(lo / prf));
    const int m = n * static_cast<int>(std::ceil(hi / prf)) - base;
    const int count = last - first;

    std::rotate(data.begin(), data.begin() + n / 2, data.end());
    compute_axis_dft_in_place(data, 0, 0, false);

    FrequencyUFRResult result{CF_VEC_2D(count, CF_VEC_1D(nr)), D_VEC_1D(count), df};

    for (int offset = 0; offset < nr; offset += 256)
    {
        const int stop = std::min(nr, offset + 256);
        CF_VEC_2D rows(stop - offset, CF_VEC_1D(m));
        #pragma omp parallel for
        for (int r = offset; r < stop; ++r)
            for (int j = 0; j < m; ++j)
            {
                const int k = base + j;
                const double f = k * df - dc[r];
                rows[r - offset][j] = data[wrap_bin(k, n)][r] * std::polar(1.0, PI * f * f / ks);
            }
        lowpass(rows, widths, 1.0 / (m * df), offset);

        #pragma omp parallel for
        for (int k = first; k < last; ++k)
        {
            const int i = wrap_bin(k, count);
            result.frequencies[i] = k * df;
            for (int r = offset; r < stop; ++r)
            {
                const double f = k * df - dc[r];
                result.data[i][r] = rows[r - offset][k - base] * std::polar(double(count) / n, -PI * f * f / ks);
            }
        }
    }
    data.clear();
    return result;
}


CF_VEC_2D azimuth_time_ufr(
    const CF_VEC_2D& data, const D_VEC_1D& dc, const D_VEC_1D& ka,
    double dc_rate, double prf, double bd, double df, FocusedTimeGrid* grid, double alpha)
{
    const double ks = -dc_rate;
    check_grid(data, dc, ka, ks, prf, bd);
    if (!(df > 0 && std::isfinite(df))) throw std::invalid_argument("Invalid Doppler spacing");
    const int n = data.size(), nr = dc.size();
    const double dt = 1.0 / (n * df);
    const double tb = 1.0 / df; // no frequency decimation
    const int ref = nr / 2;
    const double center = -dc[ref] / ka[ref];
    D_VEC_1D kt(nr), linear(nr);
    for (int r = 0; r < nr; ++r)
    {
        kt[r] = -ka[r] * ks / (ks - ka[r]);
        linear[r] = (kt[r] + ka[r]) * (-dc[r] / ka[r]);
    }

    const double available_duration = tb - (n * df - 2 * bd) / ka[ref];
    const double duration = TARGET_DURATION;

    if (!(duration > 0)) throw std::invalid_argument("Invalid focused time extent");

    std::cout << "PRF: " << prf << std::endl;
    std::cout << "Burst Length: " << tb << std::endl;
    std::cout << "Available Duration: " << available_duration << std::endl;
    std::cout << "Target Duration: " << TARGET_DURATION << std::endl;
    std::cout << "Duration: " << duration << std::endl;
    std::cout << "Doppler Bandwidth: " << bd << std::endl;

    const int out = std::max(int(std::round(prf * tb)), int(std::ceil(duration * bd)));    

    const double output_prf = double(out) / duration;
    std::cout << "Output PRF: " << output_prf << std::endl;

    const double start = center - duration / 2;
    if (grid) *grid = {output_prf, start};
    const int first = int(std::floor(start / dt)) - 1;
    const int m = int(std::ceil(duration / dt)) + 4;
    const double spacing = 1.0 / (m * dt);
    D_VEC_1D window(m, 0.0);
    for (int j = 0; j < m; ++j)
    {
        const double f = std::min(j, m - j) * spacing;
        if (f <= bd / 2)
            window[j] = alpha + (1 - alpha) * std::cos(2 * PI * f / bd);
    }

    auto phase = [&](int r, double t) {
        return PI * t * (2 * linear[r] - kt[r] * t);
    };
    CF_VEC_2D result(out, CF_VEC_1D(nr));

    for (int offset = 0; offset < nr; offset += 256)
    {
        const int stop = std::min(nr, offset + 256);
        CF_VEC_2D rows(stop - offset, CF_VEC_1D(m));
        #pragma omp parallel for
        for (int r = offset; r < stop; ++r)
            for (int j = 0; j < m; ++j)
            {
                const int k = first + j;
                rows[r - offset][j] = data[wrap_bin(k, n)][r] * std::polar(1.0, phase(r, k * dt));
            }
        compute_axis_dft_in_place(rows, 0, 1, false);
        #pragma omp parallel for
        for (int r = 0; r < stop - offset; ++r)
            for (int j = 0; j < m; ++j)
                rows[r][j] *= window[j];
        compute_axis_dft_in_place(rows, 0, 1, true);

        #pragma omp parallel for
        for (int i = 0; i < out; ++i)
        {
            const double t = start + duration * i / out;
            const double x = t / dt - first;
            const int j = std::lround(x);
            const double u = x - j;
            for (int r = offset; r < stop; ++r)
            {
                const auto& y = rows[r - offset];
                const auto sample = y[j] + 0.5 * u * ((y[j+1] - y[j-1])
                                    + u * (y[j+1] - 2.0 * y[j] + y[j-1]));
                result[i][r] = sample * std::polar(1.0, -phase(r, t));
            }
        }
    }
    return result;
}


D_VEC_1D get_effective_velocities(
    const STATE_VECTORS& orbit, const STATE_VECTOR& state, double time,
    const D_VEC_1D& slant_ranges)
{
    const auto& p = state.position;
    const auto& v = state.velocity;
    const double speed = std::hypot(v[0], v[1], v[2]);
    const double radius = std::hypot(p[0], p[1], p[2]);
    if (!(speed > 0 && radius > 0)) throw std::invalid_argument("Invalid zero-Doppler orbit geometry");

    // In the plane perpendicular to velocity, construct the nadir and right-look axes.
    const double along = (p[0]*v[0] + p[1]*v[1] + p[2]*v[2]) / speed;
    const double height = std::sqrt(radius*radius - along*along);
    if (!(height > 0)) throw std::invalid_argument("Invalid zero-Doppler orbit geometry");
    double down[3], right[3], look[3];
    for (int i = 0; i < 3; ++i)
        down[i] = (along*v[i]/speed - p[i]) / height;
    for (int i = 0; i < 3; ++i)
    {
        const int j = (i+1)%3, k = (i+2)%3;
        right[i] = (down[j]*v[k] - down[k]*v[j]) / speed;
    }

    // Velocity differences estimate Earth-fixed acceleration at interval
    // midpoints. Interpolate between them to avoid steps across bursts.
    double acceleration[3];
    const auto& times = orbit.times;
    if (times.size() < 2)
    {
        // Circular motion fallback for a single state vector.
        for (int k = 0; k < 3; ++k)
            acceleration[k] = -p[k] * speed * speed / (radius * radius);
    }
    else
    {
        auto midpoint = [&](size_t j) { return std::midpoint(times[j], times[j+1]); };
        size_t j = 0;
        while (j + 2 < times.size() && midpoint(j+1) < time) ++j;
        const size_t next = std::min(j+1, times.size()-2);
        const double weight = j == next ? 0.0 :
            std::clamp((time-midpoint(j))/(midpoint(next)-midpoint(j)), 0.0, 1.0);
        for (int k = 0; k < 3; ++k)
        {
            auto slope = [&](size_t index) {
                const double dt = times[index+1] - times[index];
                if (!(dt > 0)) throw std::invalid_argument("Orbit times must increase");
                return (orbit.velocities[index+1][k] - orbit.velocities[index][k]) / dt;
            };
            acceleration[k] = std::lerp(slope(j), slope(next), weight);
        }
    }

    D_VEC_1D result;
    result.reserve(slant_ranges.size());
    for (double range : slant_ranges)
    {
        // Iterate the geocentric radius at the footprint on the WGS84 ellipsoid.
        double earth = radius / std::hypot(p[0]/SEMI_MAJOR, p[1]/SEMI_MAJOR, p[2]/SEMI_MINOR);
        double vertical = 0;
        for (int iter = 0; iter < 4; ++iter)
        {
            vertical = (radius*radius + range*range - earth*earth) / (2*height);
            if (std::abs(vertical) > range) throw std::domain_error("Slant range misses WGS84 in the zero-Doppler plane");
            const double across = std::sqrt(range*range - vertical*vertical);
            for (int i = 0; i < 3; ++i)
                look[i] = vertical*down[i] + across*right[i];
            const double z = p[2] + look[2];
            const double ratio = SEMI_MAJOR / SEMI_MINOR;
            earth = std::sqrt(SEMI_MAJOR*SEMI_MAJOR - z*z*(ratio*ratio - 1));
        }

        // At zero Doppler, R * R'' = |v|^2 - (target - position) dot a.
        double squared = speed * speed;
        for (int k = 0; k < 3; ++k)
            squared -= look[k] * acceleration[k];
        if (!(squared > 0 && std::isfinite(squared)))
            throw std::domain_error("Invalid effective velocity");
        result.push_back(std::sqrt(squared));
    }
    return result;
}

D_VEC_1D apply_secondary_range_compression(
    CF_VEC_1D& range_line,
    const D_VEC_1D& effective_velocities,
    const D_VEC_1D& slant_ranges,
    const D_VEC_1D& range_freqs,
    double az_freq
) {
    const int n = range_line.size();
    D_VEC_1D factors(n, 1.0);
    if (az_freq == 0) return factors;
    for (int j = 0; j < n; ++j)
        factors[j] = std::sqrt(1 - std::pow(WAVELENGTH * az_freq / (2 * effective_velocities[j]), 2));

    // A range FFT bin contains contributions from every range cell. Evaluate
    // -pi/K_SRC at mid-swath; keep the full range-dependent D for migration.
    const int ref = n / 2;
    const double coefficient = -PI * SPEED_OF_LIGHT * slant_ranges[ref] * az_freq * az_freq /
        (2 * std::pow(effective_velocities[ref], 2) * std::pow(CENTER_FREQ, 3) * std::pow(factors[ref], 3));
    for (int j = 0; j < n; ++j)
        range_line[j] *= std::polar(1.0, coefficient * range_freqs[j] * range_freqs[j]);
    return factors;
}

namespace {
constexpr int radius = 12;
constexpr int phases = 1024;

D_VEC_2D migration_kernel()
{
    auto sinc = [](double x) { return x == 0 ? 1.0 : std::sin(PI * x) / (PI * x); };
    D_VEC_2D table(phases, D_VEC_1D(2 * radius));
    for (int k = 0; k < phases; ++k)
        for (int tap = 0; tap < 2 * radius; ++tap)
        {
            const double x = tap + 1 - radius - double(k) / phases;
            table[k][tap] = sinc(x) * sinc(x / radius);
        }
    return table;
}
}

void apply_range_cell_migration_correction(
    CF_VEC_1D& range_line,
    const D_VEC_1D& slant_ranges,
    double range_spacing,
    const D_VEC_1D& rcmc_factors
) {
    // Pull the echo at R/D back to R. Samples beyond the recorded swath are zero.
    static const auto kernel = migration_kernel();
    const int n = range_line.size();
    const auto input = range_line;
    for (int j = 0; j < n; ++j)
    {
        const double shift = slant_ranges[j] * (1 / rcmc_factors[j] - 1) / range_spacing;
        if (!(shift >= 0 && shift < n - j + radius))
        {
            range_line[j] = {};
            continue;
        }
        const long phase = std::lround(shift * phases);
        const int center = j + phase / phases;
        if (phase % phases == 0)
        {
            range_line[j] = center < n ? input[center] : cdouble{};
            continue;
        }
        const int start = center + 1 - radius;
        const auto& weights = kernel[phase % phases];
        cdouble value{};
        for (int tap = std::max(0, -start); tap < std::min(2 * radius, n - start); ++tap)
            value += input[start + tap] * weights[tap];
        range_line[j] = value;
    }
}
