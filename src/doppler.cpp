#include "doppler.h"


D_VEC_1D get_wrapped_estimates(CF_VEC_2D& range_compressed, const double& prf)
{
    int num_az = range_compressed.size();
    int num_rng = range_compressed[0].size();

    CF_VEC_1D phase_difference_sum(num_rng);

    for (int rng_line = 0; rng_line < num_rng; rng_line++)
    {        
        for (int az_line = 0; az_line < num_az - 1; az_line++)
        {
            std::complex<double> current_sample = range_compressed[az_line][rng_line];
            std::complex<double> next_sample    = range_compressed[az_line+1][rng_line];

            phase_difference_sum[rng_line] += current_sample * std::conj(next_sample);
        }
    }

    std::cout << "Wrapped F_DC: " 
              << phase_difference_sum.front() 
              << ", " 
              << phase_difference_sum.back() 
              << std::endl;

    D_VEC_1D wrapped_estimates(num_rng);

    std::transform(
        phase_difference_sum.begin(), phase_difference_sum.end(),
            wrapped_estimates.begin(),
                [prf] (const std::complex<double>& v) {
                    return -prf * std::arg(v) / (2 * PI);
                }
    );

    return wrapped_estimates;
}


D_VEC_1D get_unwrapped_estimates(
    D_VEC_1D& fine_dc_estimates,
    D_VEC_1D& offset_rng_times,
    const double& prf,
    const int& dense_grid_scalar = 8
) {
    int num_est = fine_dc_estimates.size();
    float dt = offset_rng_times[1] - offset_rng_times[0];

    D_VEC_1D unwrapped_estimates(num_est);
    CF_VEC_1D F(num_est * dense_grid_scalar);
    D_VEC_1D F_norm_squared(num_est * dense_grid_scalar);

    std::transform(
        fine_dc_estimates.begin(), fine_dc_estimates.end(),
            F.begin(),
                [prf] (const double& dc_est) {
                    return std::floor(std::abs(std::exp(2.0 * I * PI * dc_est / prf)));
                }
    );

    compute_1d_dft_in_place(F, 0, false);

    std::transform(
        F.begin(), F.end(),
            F_norm_squared.begin(),
                [] (std::complex<double>& n) {
                    return std::abs(n) * std::abs(n);
                }
    );

    D_VEC_1D::iterator max = std::max_element(F_norm_squared.begin(), F_norm_squared.end());
    D_VEC_1D freqs = fftfreq(num_est * dense_grid_scalar, dt);

    int max_index = std::distance(F_norm_squared.begin(), max);

    double v = freqs[max_index];
    double a = v / dt;
    double b = std::arg(F[max_index]) / (2.0 * PI);

    std::transform(
        fine_dc_estimates.begin(), fine_dc_estimates.end(),
            offset_rng_times.begin(), unwrapped_estimates.begin(),
                [prf, a, b] (double& dc_est, double& time) {
                    std::complex<double> res_phase_1 = std::exp(2.0 * I * PI * dc_est / prf);
                    std::complex<double> res_phase_2 = std::exp(-1.0 * I * (a * time + b));
                    double res = std::arg(res_phase_1 * res_phase_2) / (2.0 * PI);

                    return (a * time + b + res) * prf;
                }
    );

    return unwrapped_estimates;
}


CF_VEC_1D get_deramping_signal(
    const int& num_az_samples,
    const double& doppler_centroid_rate,
    const double& burst_duration
) {
    const std::vector<double> times = linspace(0, burst_duration, num_az_samples);
    CF_VEC_1D deramping_signal(num_az_samples);
    for (int i = 0; i < num_az_samples; ++i)
    {
        const double t = times[i] - (burst_duration / 2.0);
        deramping_signal[i] = std::exp(I * PI * doppler_centroid_rate * t * t);
    }
    return deramping_signal;
}


CF_VEC_2D dce_preconditioning(
    CF_VEC_2D& range_compressed,
    const double& doppler_centroid_rate,
    const double& burst_duration
) {
    int num_az = range_compressed.size();
    int num_rng = range_compressed[0].size();

    CF_VEC_1D deramping_signal = get_deramping_signal(num_az, doppler_centroid_rate, burst_duration);

    CF_VEC_2D preconditioned = transpose(range_compressed);

    for (int rng_line = 0; rng_line < num_rng; rng_line++)
    {
        std::transform(
            deramping_signal.begin(), deramping_signal.end(),
                preconditioned[rng_line].begin(), preconditioned[rng_line].begin(),
                    [] (std::complex<double> deramp, std::complex<double> rc) {
                        return rc * deramp;
                    }
        );
    }

    return transpose(preconditioned);
}


D_VEC_1D get_doppler_centroid(
    CF_VEC_2D& range_compressed,
    const double& doppler_centroid_rate,
    const double& burst_duration,
    L0Packet& first_packet,
    const int& num_rng_blocks,
    DopplerPolynomial* polynomial
) {
    int num_rng = range_compressed[0].size();
    int rng_block_size = num_rng / num_rng_blocks;

    D_VEC_1D  rng_times = first_packet.get_slant_range_times(num_rng_blocks);

    double prf = 1.0 / (first_packet.get_pri() * 1e-6);
    double initial_time = rng_times[0];

    CF_VEC_2D precoditioned_burst = dce_preconditioning(range_compressed, doppler_centroid_rate, burst_duration);
    D_VEC_1D  wrapped_estimates   = get_wrapped_estimates(precoditioned_burst, prf);
    D_VEC_1D  fine_dc_estimates(num_rng_blocks);

    for (int rng_block_index = 0; rng_block_index < num_rng_blocks; rng_block_index++)
    {
        int start_index = rng_block_index * rng_block_size;
        int end_index   = start_index + rng_block_size < num_rng ?
                            start_index + rng_block_size 
                            :
                            num_rng - 1;

        D_VEC_1D rng_block(
            wrapped_estimates.begin() + start_index,
            wrapped_estimates.begin() + end_index
        );

        double dc_sum = std::accumulate(rng_block.begin(), rng_block.end(), 0.0);

        fine_dc_estimates[rng_block_index] = dc_sum / (double(end_index) - double(start_index));
    }

    std::transform(
        rng_times.begin(), rng_times.end(),
            rng_times.begin(),
                [initial_time] (const double& t) {
                    return t - initial_time;
                }
    );

    D_VEC_1D unwrapped_estimates = get_unwrapped_estimates(fine_dc_estimates, rng_times, prf, 8);
    D_VEC_1D poly = polyfit(rng_times, unwrapped_estimates);

    rng_times = first_packet.get_slant_range_times(num_rng);
    double t0 = rng_times.front();
    if (polynomial)
        *polynomial = {{poly[0], poly[1], poly[2]}, t0, rng_times.back()};

    std::for_each(
        rng_times.begin(), rng_times.end(),
            [t0] (double& t) {
                t -= t0;
            }
    );

    unwrapped_estimates = D_VEC_1D(num_rng);

    std::transform(
        rng_times.begin(), rng_times.end(),
            unwrapped_estimates.begin(),
                [poly] (const double& t) {
                    return (poly[0] + poly[1] * t + poly[2] * t * t); 
                } 
    );

    std::cout << "Unwrapped F_DC: " 
              << unwrapped_estimates.front() 
              << ", " 
              << unwrapped_estimates.back()
              << std::endl;

    return unwrapped_estimates;
}


double get_doppler_centroid_rate(PACKET_VEC_1D& burst_packets, const double& velocity)
{
    double pri = burst_packets[0].get_pri() * 1e-6;
    double first_angle = burst_packets.front().get_azimuth_beam_angle();
    double last_angle = burst_packets.back().get_azimuth_beam_angle();
    double antenna_steering_rate = ((last_angle - first_angle) / (pri * burst_packets.size()));

    return (-2 * velocity * antenna_steering_rate) / WAVELENGTH;
}
