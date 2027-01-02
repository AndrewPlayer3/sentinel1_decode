#pragma once

#include <algorithm>
#include <execution>
#include <iostream>
#include <vector>
#include <complex>
#include <numeric>

#include "structs.h"
#include "misc_types.h"
#include "omp.h"
#include "fftw3.h"


CF_VEC_1D linspace(
    const std::complex<double>& start,
    const std::complex<double>& end,
    const int& size
);

D_VEC_1D linspace(
    const double& start, 
    const double& end, 
    const int&   size
);

D_VEC_1D linear_resample(
    const D_VEC_1D& arr,
    const int& num_output_samples
);

CF_VEC_1D linear_resample(
    const CF_VEC_1D& arr,
    const int& num_output_samples
);

CF_VEC_1D quadratic_resample(
    const CF_VEC_1D& arr,
    const int& num_output_samples
);

D_VEC_1D polyfit(
    const D_VEC_1D& x,
    const D_VEC_1D& y,
    const D_VEC_1D& weights = {}
);

double polyval(
    const D_VEC_1D& coeffs, 
    const double& x
);

std::complex<double> sinc_interpolate(
    const CF_VEC_1D& signal,
    double t,           // fractional index to interpolate (can be non-integer)
    int L = 8          // half-width of sinc kernel (total support = 2L + 1)
);

F_VEC_1D flatten(
    const F_VEC_2D& values
);

D_VEC_1D flatten(
    const D_VEC_2D& values
);

CF_VEC_1D flatten(
    const CF_VEC_2D& values
);

void conjugate_in_place(
    CF_VEC_1D& complex_samples
);

void apply_hanning_window_in_place(
    CF_VEC_1D& complex_samples
);

void apply_hanning_window_in_place(
    CF_VEC_2D& complex_samples
);

D_VEC_1D norm_1d(
    const CF_VEC_1D& complex_values,
    const bool& log_scale
);

std::vector<std::vector<float>> norm_2d(
    const CF_VEC_2D& complex_values,
    const bool& log_scale
);

D_VEC_1D magnitude_1d(
    const CF_VEC_1D& complex_values
);

std::vector<std::vector<float>> magnitude_2d(
    const CF_VEC_2D& complex_values
);

CF_VEC_2D transpose(
    const CF_VEC_2D& arr
);

D_VEC_2D transpose(
    const D_VEC_2D& arr
);

D_VEC_1D fftfreq(
    int n,
    double d
);

CF_VEC_1D compute_1d_dft(
    const CF_VEC_1D& complex_signal,
          int   fft_size,
    const bool& inverse
);

void compute_1d_dft_in_place(
          CF_VEC_1D& signal,
          int   fft_size,
    const bool& inverse
);

void _compute_axis_dft(
    CF_VEC_2D&  signals,
          int&  fft_size,
    const bool& inverse
);

CF_VEC_2D compute_axis_dft(
    CF_VEC_2D&  signals,
          int   fft_size,
    const int&  axis,
    const bool& inverse
);

void compute_axis_dft_in_place(
    CF_VEC_2D&  signals,
    int fft_size,
    const int&  axis,
    const bool& inverse
);

CF_VEC_2D compute_2d_dft(
    const CF_VEC_2D& complex_samples,
    const bool& inverse,
    unsigned int fft_rows,
    unsigned int fft_cols
);

CF_VEC_2D spectrogram(CF_VEC_1D& signal, const int& fft_size, const int& stride);

void eccm(
    CF_VEC_2D& signals,
    const int& fft_size,
    const int& stride,
    const double& detection_threshold,
    const double& mitigation_threshold,
    const char& rx_pol = 'V'
);

D_VEC_1D scale(
    const CF_VEC_1D& signal,
    const std::string& scaling_mode
);

std::vector<float> scale(
    const CF_VEC_2D& signal,
    const std::string& scaling_mode
);

std::vector<fftw_plan> get_fftw_plans(CF_VEC_2D& signals, const int& direction = FFTW_FORWARD);

void destroy_fftw_plans(std::vector<fftw_plan>& plans);

void fftshift_in_place(CF_VEC_1D& signal);

void fftshift_in_place(CF_VEC_2D& signals);
