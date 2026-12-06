#include <iostream>
#include <fstream>
#include <iomanip>
#include <vector>
#include <cmath>
#include <algorithm>
#include <random>
#include <stdint.h>

// =========================================================================
// Configuration & Fixed-Point Formats (16-bit across PC <-> Zybo)
// =========================================================================

const double FS = 250.0;                                      // Sampling frequency (Hz)
const double DURATION_SEC = 10.0;                             // Evaluated ground-truth duration (s)
const int EVAL_SAMPLES = static_cast<int>(FS * DURATION_SEC); // 2500 samples
const int MAX_WINDOW_SIZE = 512;
const int EVAL_START = MAX_WINDOW_SIZE / 4;                   // 128 samples (edge trim for N=512)
const int TOTAL_SAMPLES = EVAL_SAMPLES + MAX_WINDOW_SIZE;     // 3012 samples (exact 10s common interior)

const float TRUE_BPM = 72.0f;                                 // Known ground-truth heart rate (BPM)

// ECG Signal: Q5.11 in int16_t -> range [-16.0, +15.9995] mV, resolution ~0.488 uV
constexpr int SIGNAL_FRAC_BITS = 11;
constexpr float SIGNAL_SCALE = static_cast<float>(1 << SIGNAL_FRAC_BITS);
constexpr float INV_SIGNAL_SCALE = 1.0f / SIGNAL_SCALE;

// Heart Rate: Q9.7 in int16_t -> range [-256.0, +255.992] BPM, resolution ~0.0078 BPM
constexpr int HR_FRAC_BITS = 7;
constexpr float INV_HR_SCALE = 1.0f / static_cast<float>(1 << HR_FRAC_BITS);

typedef int16_t dwt_data_t;

inline dwt_data_t saturate_int16(int64_t val) {
    if (val > 32767)  return 32767;
    if (val < -32768) return -32768;
    return static_cast<dwt_data_t>(val);
}

inline dwt_data_t float_to_q5_11(float val) {
    return saturate_int16(static_cast<int64_t>(std::llround(val * SIGNAL_SCALE)));
}

inline float q5_11_to_float(dwt_data_t val) {
    return static_cast<float>(val) * INV_SIGNAL_SCALE;
}

inline float q9_7_to_float(dwt_data_t val) {
    return static_cast<float>(val) * INV_HR_SCALE;
}

// =========================================================================
// Synthetic ECG + Multi-Source Noise Generator (Testbench / Ground Truth)
// =========================================================================

void generate_synthetic_ecg(
    std::vector<float>& clean_ecg,
    int num_samples,
    double fs,
    float true_bpm
) {
    clean_ecg.resize(num_samples);

    struct WaveComponent {
        double amp;
        double width;
        double center;
    };

    const WaveComponent waves[5] = {
        {  0.12, 0.25, -1.15 },  // P wave
        { -0.10, 0.06, -0.18 },  // Q wave
        {  1.00, 0.08,  0.00 },  // R peak
        { -0.22, 0.07,  0.17 },  // S wave
        {  0.28, 0.42,  1.50 }   // T wave
    };

    const double pi = 3.14159265358979323846;
    const double period_sec = 60.0 / static_cast<double>(true_bpm);

    for (int n = 0; n < num_samples; n++) {
        double t = static_cast<double>(n) / fs;
        double cycle_pos = std::fmod(t + 0.35 * period_sec, period_sec) / period_sec;
        double theta = (cycle_pos * 2.0 - 1.0) * pi;

        double val = 0.0;
        for (int w = 0; w < 5; w++) {
            double dtheta = theta - waves[w].center;
            if (dtheta > pi)  dtheta -= 2.0 * pi;
            if (dtheta < -pi) dtheta += 2.0 * pi;
            val += waves[w].amp * std::exp(-(dtheta * dtheta) / (2.0 * waves[w].width * waves[w].width));
        }
        clean_ecg[n] = static_cast<float>(val);
    }
}

void add_ecg_noise(
    const std::vector<float>& clean_ecg,
    std::vector<float>& noisy_ecg,
    double fs,
    double hf_sigma,
    double pli_amp,
    double bw_amp,
    unsigned int seed = 42
) {
    const double pi = 3.14159265358979323846;
    const int num_samples = static_cast<int>(clean_ecg.size());
    noisy_ecg.resize(num_samples);

    std::mt19937 rng(seed);
    std::normal_distribution<double> gauss(0.0, hf_sigma);

    for (int n = 0; n < num_samples; n++) {
        double t = static_cast<double>(n) / fs;
        double hf_noise = gauss(rng);
        double pli_noise = pli_amp * std::sin(2.0 * pi * 50.0 * t + 0.4);
        double bw_noise = bw_amp * (0.7 * std::sin(2.0 * pi * 0.20 * t + 0.2)
                                  + 0.3 * std::cos(2.0 * pi * 0.08 * t + 1.1));
        noisy_ecg[n] = clean_ecg[n] + static_cast<float>(hf_noise + pli_noise + bw_noise);
    }
}

// =========================================================================
// Exact 16-bit Q5.11 DWT / IDWT Core (from full_ecg_16_bit.cpp / dwt.cpp)
// =========================================================================

template <int WINDOW_SIZE, int DWT_LEVELS>
void DWT_calculations(
    const dwt_data_t PL_storage[2][WINDOW_SIZE / 2],
    const int oldest_storage_idx,
    const dwt_data_t thresholds[3],
    const bool inverse,
    dwt_data_t output[WINDOW_SIZE / 2],
    dwt_data_t detail_coefficient2[WINDOW_SIZE / 4],
    dwt_data_t detail_coefficient3[WINDOW_SIZE / 8],
    dwt_data_t detail_coefficient4[WINDOW_SIZE / 16]
) {
    static_assert(DWT_LEVELS == 4 || DWT_LEVELS == 8,
                  "DWT_LEVELS must be either 4 or 8.");
    static_assert((WINDOW_SIZE & (WINDOW_SIZE - 1)) == 0,
                  "WINDOW_SIZE must be a power of 2.");
    static_assert(WINDOW_SIZE >= (1 << DWT_LEVELS),
                  "WINDOW_SIZE must be >= 2^DWT_LEVELS (16 for 4 levels, 256 for 8 levels).");

    constexpr int PL_STORAGE_SIZE = WINDOW_SIZE / 2;

    // Daubechies 4 (8-tap) filter coefficients quantized to Q1.15 (scaled by 2^15 = 32768)
    static const int16_t DWT_G[8] = {
         7549,  23424,  20673,   -917,
        -6129,   1011,   1078,   -347
    };

    static const int16_t DWT_H[8] = {
         -347,  -1078,   1011,   6129,
         -917, -20673,  23424,  -7549
    };

    constexpr int A4_SIZE = WINDOW_SIZE / 16;
    constexpr int D5_SIZE = (WINDOW_SIZE >= 32)  ? (WINDOW_SIZE / 32)  : 1;
    constexpr int D6_SIZE = (WINDOW_SIZE >= 64)  ? (WINDOW_SIZE / 64)  : 1;
    constexpr int D7_SIZE = (WINDOW_SIZE >= 128) ? (WINDOW_SIZE / 128) : 1;
    constexpr int D8_SIZE = (WINDOW_SIZE >= 256) ? (WINDOW_SIZE / 256) : 1;

    static dwt_data_t a4[A4_SIZE]; // Used when DWT_LEVELS == 4
    static dwt_data_t d5[D5_SIZE]; // Used when DWT_LEVELS == 8
    static dwt_data_t d6[D6_SIZE];
    static dwt_data_t d7[D7_SIZE];
    static dwt_data_t d8[D8_SIZE];

    const int coeff_frac_bits = 15;
    const int64_t round_bias = 1LL << (coeff_frac_bits - 1);
    const int trim = WINDOW_SIZE / 4;

    dwt_data_t buf_a[WINDOW_SIZE];
    dwt_data_t buf_b[WINDOW_SIZE];

    if (!inverse) {
        int newest_storage_idx = (oldest_storage_idx == 0) ? 1 : 0;
        LOAD_WINDOW: for (int i = 0; i < PL_STORAGE_SIZE; i++) {
            buf_a[i] = PL_storage[oldest_storage_idx][i];
            buf_a[i + PL_STORAGE_SIZE] = PL_storage[newest_storage_idx][i];
        }

        int in_len = WINDOW_SIZE;
        FWD_LEVEL: for (int level = 0; level < DWT_LEVELS; level++) {
            int out_len = in_len >> 1;
            int in_mask = in_len - 1;

            FWD_N: for (int n = 0; n < out_len; n++) {
                int64_t acc_a = 0;
                int64_t acc_d = 0;

                FWD_K: for (int k = 0; k < 8; k++) {
                    int x_idx = (2 * n + k) & in_mask;
                    dwt_data_t x_val = ((level & 1) == 0) ? buf_a[x_idx] : buf_b[x_idx];
                    acc_a += static_cast<int64_t>(x_val) * static_cast<int64_t>(DWT_G[k]);
                    acc_d += static_cast<int64_t>(x_val) * static_cast<int64_t>(DWT_H[k]);
                }

                dwt_data_t res_a = saturate_int16((acc_a + round_bias) >> coeff_frac_bits);
                dwt_data_t res_d = saturate_int16((acc_d + round_bias) >> coeff_frac_bits);

                if (level < DWT_LEVELS - 1) {
                    if ((level & 1) == 0) {
                        buf_b[n] = res_a;
                    } else {
                        buf_a[n] = res_a;
                    }
                } else if (DWT_LEVELS == 4) {
                    a4[n] = res_a;
                }

                switch (level) {
                    case 1: detail_coefficient2[n] = res_d; break;
                    case 2: detail_coefficient3[n] = res_d; break;
                    case 3: detail_coefficient4[n] = res_d; break;
                    case 4: if (DWT_LEVELS == 8) d5[n] = res_d; break;
                    case 5: if (DWT_LEVELS == 8) d6[n] = res_d; break;
                    case 6: if (DWT_LEVELS == 8) d7[n] = res_d; break;
                    case 7: if (DWT_LEVELS == 8) d8[n] = res_d; break;
                    default: break;
                }
            }

            in_len = out_len;
        }
    } else {
        int out_len = WINDOW_SIZE >> (DWT_LEVELS - 1);

        INV_LEVEL: for (int level = DWT_LEVELS - 1; level >= 0; level--) {
            int out_mask = out_len - 1;

            INV_N: for (int n = 0; n < out_len; n++) {
                int64_t acc = 0;

                INV_K: for (int k = 0; k < 8; k++) {
                    int idx = (n - k) & out_mask;

                    if ((idx & 1) == 0) {
                        int sub_idx = idx >> 1;

                        dwt_data_t a_val = 0;
                        if (level < DWT_LEVELS - 1) {
                            a_val = ((level & 1) == 1) ? buf_a[sub_idx] : buf_b[sub_idx];
                        } else if (DWT_LEVELS == 4) {
                            a_val = a4[sub_idx];
                        }

                        dwt_data_t d_val = 0;
                        switch (level) {
                            case 7: if (DWT_LEVELS == 8) d_val = d8[sub_idx]; break;
                            case 6: if (DWT_LEVELS == 8) d_val = d7[sub_idx]; break;
                            case 5: if (DWT_LEVELS == 8) d_val = d6[sub_idx]; break;
                            case 4: if (DWT_LEVELS == 8) d_val = d5[sub_idx]; break;
                            case 3: { // D4: Soft threshold
                                dwt_data_t val = detail_coefficient4[sub_idx];
                                dwt_data_t th = thresholds[2];
                                if (val > th)       d_val = static_cast<dwt_data_t>(val - th);
                                else if (val < -th) d_val = static_cast<dwt_data_t>(val + th);
                                else                d_val = 0;
                                break;
                            }
                            case 2: { // D3: Soft threshold
                                dwt_data_t val = detail_coefficient3[sub_idx];
                                dwt_data_t th = thresholds[1];
                                if (val > th)       d_val = static_cast<dwt_data_t>(val - th);
                                else if (val < -th) d_val = static_cast<dwt_data_t>(val + th);
                                else                d_val = 0;
                                break;
                            }
                            case 1: { // D2: Hard threshold
                                dwt_data_t val = detail_coefficient2[sub_idx];
                                int32_t abs_val = (val < 0) ? -static_cast<int32_t>(val)
                                                            : static_cast<int32_t>(val);
                                d_val = (abs_val <= thresholds[0]) ? static_cast<dwt_data_t>(0) : val;
                                break;
                            }
                            default: // D1 = 0
                                d_val = 0;
                                break;
                        }

                        acc += static_cast<int64_t>(a_val) * static_cast<int64_t>(DWT_G[k])
                             + static_cast<int64_t>(d_val) * static_cast<int64_t>(DWT_H[k]);
                    }
                }

                dwt_data_t res = saturate_int16((acc + round_bias) >> coeff_frac_bits);

                if ((level & 1) == 1) {
                    buf_b[n] = res;
                } else {
                    buf_a[n] = res;
                }
            }

            out_len <<= 1;
        }

        STORE_OUTPUT: for (int i = 0; i < PL_STORAGE_SIZE; i++) {
            output[i] = buf_a[trim + i];
        }
    }
}

// =========================================================================
// Exact Fixed-Point PS Algorithms from full_ecg_16_bit.cpp
// =========================================================================

template <int WINDOW_SIZE>
static int32_t compute_abs_median_fixed(const dwt_data_t* arr, int len) {
    int32_t abs_vals[WINDOW_SIZE / 4];
    for (int i = 0; i < len; i++) {
        int32_t v = static_cast<int32_t>(arr[i]);
        abs_vals[i] = (v < 0) ? -v : v;
    }
    std::sort(abs_vals, abs_vals + len);

    int mid = len / 2;
    if (len % 2 == 1) {
        return abs_vals[mid];
    } else {
        return (abs_vals[mid - 1] + abs_vals[mid]) >> 1;
    }
}

template <int WINDOW_SIZE>
void calculate_thresholds(
    dwt_data_t thresholds[3],
    const dwt_data_t detail_coefficient2[WINDOW_SIZE / 4],
    const dwt_data_t detail_coefficient3[WINDOW_SIZE / 8],
    const dwt_data_t detail_coefficient4[WINDOW_SIZE / 16]
) {
    constexpr int MULT_FRAC_BITS = 12;
    constexpr int64_t MULT_ROUND = 1LL << (MULT_FRAC_BITS - 1);

    const int32_t mult_d2 = static_cast<int32_t>(
        std::llround((1.2 / 0.6745) * std::sqrt(2.0 * std::log(static_cast<double>(WINDOW_SIZE))) * (1 << MULT_FRAC_BITS))
    );
    const int32_t mult_d34 = static_cast<int32_t>(
        std::llround((0.8 / 0.6745) * std::sqrt(2.0 * std::log(static_cast<double>(WINDOW_SIZE))) * (1 << MULT_FRAC_BITS))
    );

    int32_t med2 = compute_abs_median_fixed<WINDOW_SIZE>(detail_coefficient2, WINDOW_SIZE / 4);
    int32_t med3 = compute_abs_median_fixed<WINDOW_SIZE>(detail_coefficient3, WINDOW_SIZE / 8);
    int32_t med4 = compute_abs_median_fixed<WINDOW_SIZE>(detail_coefficient4, WINDOW_SIZE / 16);

    thresholds[0] = saturate_int16((static_cast<int64_t>(med2) * mult_d2  + MULT_ROUND) >> MULT_FRAC_BITS);
    thresholds[1] = saturate_int16((static_cast<int64_t>(med3) * mult_d34 + MULT_ROUND) >> MULT_FRAC_BITS);
    thresholds[2] = saturate_int16((static_cast<int64_t>(med4) * mult_d34 + MULT_ROUND) >> MULT_FRAC_BITS);
}

struct PanTompkinsState {
    static constexpr int W = 20; // 80 ms at 250 Hz
    int16_t prev_ecg[4];
    int32_t sq_ring[W];
    int ring_idx;
    int64_t running_sum;
    long long total_samples;

    PanTompkinsState() : ring_idx(0), running_sum(0), total_samples(0) {
        for (int i = 0; i < 4; i++) prev_ecg[i] = 0;
        for (int i = 0; i < W; i++) sq_ring[i] = 0;
    }

    void process(const int16_t* clean_ecg, int32_t* mwi_out, int len) {
        for (int i = 0; i < len; i++) {
            int32_t x0 = clean_ecg[i];
            int32_t x1 = (i >= 1) ? clean_ecg[i - 1] : prev_ecg[3];
            int32_t x3 = (i >= 3) ? clean_ecg[i - 3] : prev_ecg[1 + i];
            int32_t x4 = (i >= 4) ? clean_ecg[i - 4] : prev_ecg[i];

            int32_t deriv = 0;
            if (total_samples >= 4) {
                deriv = (2 * x0 + x1 - x3 - 2 * x4) / 8;
            }

            int32_t squared = deriv * deriv;

            running_sum -= sq_ring[ring_idx];
            sq_ring[ring_idx] = squared;
            running_sum += squared;
            ring_idx = (ring_idx + 1) % W;

            mwi_out[i] = static_cast<int32_t>(running_sum / W);
            total_samples++;
        }

        for (int k = 0; k < 4; k++) {
            prev_ecg[k] = clean_ecg[len - 4 + k];
        }
    }
};

struct HeartRateState {
    static constexpr int64_t fs = 250;
    static constexpr int init_samples = 2 * 250;   // 2.0 s warm-up regardless of PL_storage_size
    static constexpr int refractory_samples = 75;  // 300 ms at 250 Hz
    static constexpr int search_back_samples = 35; // 140 ms at 250 Hz

    bool initialized;
    int32_t init_max;
    int32_t SPKI;
    int32_t NPKI;
    int32_t threshold_1;

    long long global_idx;
    long long last_qrs_idx;
    long long last_r_peak_idx;

    int32_t mwi_prev2;
    int32_t mwi_prev1;
    int16_t ecg_ring[64];

    int32_t rr_samples[3];
    int rr_count;
    int16_t current_bpm;

    HeartRateState()
        : initialized(false), init_max(0),
          SPKI(0), NPKI(0), threshold_1(0),
          global_idx(0), last_qrs_idx(-refractory_samples), last_r_peak_idx(-1),
          mwi_prev2(0), mwi_prev1(0), rr_count(0), current_bpm(0) {
        for (int i = 0; i < 64; i++) ecg_ring[i] = 0;
        for (int i = 0; i < 3; i++) rr_samples[i] = 0;
    }

    void process(const int32_t* mwi_in, const int16_t* clean_ecg, int16_t* hr_out, int len) {
        for (int i = 0; i < len; i++) {
            int32_t curr_mwi = mwi_in[i];
            ecg_ring[global_idx & 63] = clean_ecg[i];

            if (!initialized) {
                if (curr_mwi > init_max) {
                    init_max = curr_mwi;
                }
                if (global_idx >= init_samples - 1) {
                    SPKI = init_max >> 2;                   // 0.25 * init_max
                    NPKI = init_max / 20;                   // 0.05 * init_max
                    threshold_1 = NPKI + ((SPKI - NPKI) >> 2);
                    initialized = true;
                }

                hr_out[i] = 0;
                mwi_prev2 = mwi_prev1;
                mwi_prev1 = curr_mwi;
                global_idx++;
                continue;
            }

            if (global_idx >= 2) {
                long long peak_idx = global_idx - 1;

                if (mwi_prev1 > mwi_prev2 && mwi_prev1 >= curr_mwi) {
                    if ((peak_idx - last_qrs_idx) >= refractory_samples) {
                        if (mwi_prev1 > threshold_1) {
                            SPKI = static_cast<int32_t>((static_cast<int64_t>(mwi_prev1) + 7LL * SPKI) >> 3);

                            long long start_search = peak_idx - search_back_samples;
                            if (start_search < 0) start_search = 0;

                            long long true_r_idx = start_search;
                            int16_t max_r_val = ecg_ring[start_search & 63];
                            for (long long idx = start_search + 1; idx <= peak_idx; idx++) {
                                int16_t val = ecg_ring[idx & 63];
                                if (val > max_r_val) {
                                    max_r_val = val;
                                    true_r_idx = idx;
                                }
                            }

                            if (last_r_peak_idx >= 0) {
                                int32_t rr = static_cast<int32_t>(true_r_idx - last_r_peak_idx);
                                if (rr > 0) {
                                    rr_samples[rr_count % 3] = rr;
                                    rr_count++;

                                    int num_to_avg = (rr_count < 3) ? rr_count : 3;
                                    int64_t bpm_sum_q9_7 = 0;
                                    for (int k = 0; k < num_to_avg; k++) {
                                        bpm_sum_q9_7 += (60LL * fs * (1LL << HR_FRAC_BITS)) / rr_samples[k];
                                    }
                                    current_bpm = saturate_int16(bpm_sum_q9_7 / num_to_avg);
                                }
                            }

                            last_r_peak_idx = true_r_idx;
                            last_qrs_idx = peak_idx;
                        } else {
                            NPKI = static_cast<int32_t>((static_cast<int64_t>(mwi_prev1) + 7LL * NPKI) >> 3);
                        }

                        threshold_1 = NPKI + ((SPKI - NPKI) >> 2);
                    }
                }
            }

            hr_out[i] = current_bpm;
            mwi_prev2 = mwi_prev1;
            mwi_prev1 = curr_mwi;
            global_idx++;
        }
    }
};

// =========================================================================
// Design Space Exploration Runner & Metrics
// =========================================================================

struct DSEResult {
    int levels;
    int window_size;
    double snr_in_db;
    double snr_out_db;
    double snr_imp_db;
    double avg_bpm;
    double bpm_mean_error;
};

template <int WINDOW_SIZE, int DWT_LEVELS>
DSEResult run_zybo_dse_config(
    const std::vector<float>& clean_ecg,
    const std::vector<float>& noisy_ecg
) {
    constexpr int HOP = WINDOW_SIZE / 2;
    constexpr int TRIM = WINDOW_SIZE / 4;

    dwt_data_t PL_storage[2][HOP];
    dwt_data_t thresholds_pl[3] = {0, 0, 0};
    dwt_data_t output_pl[HOP];
    dwt_data_t d2_pl[WINDOW_SIZE / 4];
    dwt_data_t d3_pl[WINDOW_SIZE / 8];
    dwt_data_t d4_pl[WINDOW_SIZE / 16];
    int32_t mwi_output[HOP];
    int16_t hr_output_q9_7[HOP];

    PanTompkinsState pt_state;
    HeartRateState hr_state;

    const int total_len = static_cast<int>(noisy_ecg.size());
    std::vector<float> denoised_aligned(total_len, 0.0f);
    std::vector<float> hr_aligned(total_len, 0.0f);

    // Pre-load first half-window into PL_storage[0] as Q5.11
    int oldest_idx = 0;
    for (int i = 0; i < HOP; i++) {
        PL_storage[0][i] = float_to_q5_11(noisy_ecg[i]);
    }

    // Stream remaining half-windows (exact 16-bit Q5.11 PS <-> PL interface)
    int num_hops = total_len / HOP;
    for (int h = 1; h < num_hops; h++) {
        int newest_idx = (oldest_idx == 0) ? 1 : 0;
        int src_offset = h * HOP;
        for (int i = 0; i < HOP; i++) {
            PL_storage[newest_idx][i] = float_to_q5_11(noisy_ecg[src_offset + i]);
        }

        // Step 1: Forward DWT on PL (Q5.11)
        DWT_calculations<WINDOW_SIZE, DWT_LEVELS>(
            PL_storage, oldest_idx, thresholds_pl, false,
            output_pl, d2_pl, d3_pl, d4_pl
        );

        // Step 2: Calculate thresholds on PS (100% fixed-point Q5.11)
        calculate_thresholds<WINDOW_SIZE>(thresholds_pl, d2_pl, d3_pl, d4_pl);

        // Step 3: Thresholding + Inverse IDWT on PL (Q5.11)
        DWT_calculations<WINDOW_SIZE, DWT_LEVELS>(
            PL_storage, oldest_idx, thresholds_pl, true,
            output_pl, d2_pl, d3_pl, d4_pl
        );

        // Step 4: Pan-Tompkins & Heart Rate on PS (Q5.11 -> Q10.22 -> Q9.7)
        pt_state.process(output_pl, mwi_output, HOP);
        hr_state.process(mwi_output, output_pl, hr_output_q9_7, HOP);

        // Convert outputs back to float on PC side and align middle HOP samples
        int aligned_start = (h - 1) * HOP + TRIM;
        for (int i = 0; i < HOP; i++) {
            if (aligned_start + i < total_len) {
                denoised_aligned[aligned_start + i] = q5_11_to_float(output_pl[i]);
                hr_aligned[aligned_start + i] = q9_7_to_float(hr_output_q9_7[i]);
            }
        }

        oldest_idx = newest_idx;
    }

    // Evaluate metrics over the exact common 10.0-second interior window [EVAL_START, EVAL_START + EVAL_SAMPLES)
    double sig_power = 0.0;
    double noise_in_power = 0.0;
    double noise_out_power = 0.0;
    double bpm_sum = 0.0;
    double bpm_abs_err_sum = 0.0;
    int valid_bpm_count = 0;

    for (int n = EVAL_START; n < EVAL_START + EVAL_SAMPLES; n++) {
        double clean = static_cast<double>(clean_ecg[n]);
        double err_in = static_cast<double>(noisy_ecg[n]) - clean;
        double err_out = static_cast<double>(denoised_aligned[n]) - clean;

        sig_power += clean * clean;
        noise_in_power += err_in * err_in;
        noise_out_power += err_out * err_out;

        if (hr_aligned[n] > 0.0f) {
            double est_bpm = static_cast<double>(hr_aligned[n]);
            bpm_sum += est_bpm;
            bpm_abs_err_sum += std::fabs(est_bpm - static_cast<double>(TRUE_BPM));
            valid_bpm_count++;
        }
    }

    double snr_in_db  = 10.0 * std::log10(sig_power / noise_in_power);
    double snr_out_db = 10.0 * std::log10(sig_power / noise_out_power);
    double snr_imp_db = snr_out_db - snr_in_db;

    double avg_bpm = (valid_bpm_count > 0) ? (bpm_sum / static_cast<double>(valid_bpm_count)) : 0.0;
    double bpm_mae = (valid_bpm_count > 0) ? (bpm_abs_err_sum / static_cast<double>(valid_bpm_count)) : static_cast<double>(TRUE_BPM);

    DSEResult res;
    res.levels = DWT_LEVELS;
    res.window_size = WINDOW_SIZE;
    res.snr_in_db = snr_in_db;
    res.snr_out_db = snr_out_db;
    res.snr_imp_db = snr_imp_db;
    res.avg_bpm = avg_bpm;
    res.bpm_mean_error = bpm_mae;
    return res;
}

int main() {
    // 1. Generate 10 seconds (+ edge padding) of clean synthetic ECG & noisy ECG
    std::vector<float> clean_ecg;
    std::vector<float> noisy_ecg;

    generate_synthetic_ecg(clean_ecg, TOTAL_SAMPLES, FS, TRUE_BPM);

    // Add all 3 noise sources:
    //   hf_sigma = 0.08 mV (broadband / EMG)
    //   pli_amp  = 0.10 mV (50 Hz Denmark mains)
    //   bw_amp   = 0.20 mV (baseline wander < 0.5 Hz)
    add_ecg_noise(clean_ecg, noisy_ecg, FS, 0.08, 0.10, 0.20, 42);

    // 2. Run Design Space Exploration across 8-level and 4-level 16-bit Q5.11 configurations
    std::vector<DSEResult> results;

    // 8 levels (zeros A8 to remove baseline wander): N = 256, 512
    results.push_back(run_zybo_dse_config<256, 8>(clean_ecg, noisy_ecg));
    results.push_back(run_zybo_dse_config<512, 8>(clean_ecg, noisy_ecg));

    // 4 levels (keeps A4, thresholds D2-D4): N = 16, 32, 64, 128, 256, 512
    results.push_back(run_zybo_dse_config<16,  4>(clean_ecg, noisy_ecg));
    results.push_back(run_zybo_dse_config<32,  4>(clean_ecg, noisy_ecg));
    results.push_back(run_zybo_dse_config<64,  4>(clean_ecg, noisy_ecg));
    results.push_back(run_zybo_dse_config<128, 4>(clean_ecg, noisy_ecg));
    results.push_back(run_zybo_dse_config<256, 4>(clean_ecg, noisy_ecg));
    results.push_back(run_zybo_dse_config<512, 4>(clean_ecg, noisy_ecg));

    // 3. Write CSV results & print summary table
    std::ofstream csv("dse_results_16bit.csv");
    if (!csv.is_open()) {
        std::cerr << "Error: Could not open dse_results_16bit.csv for writing.\n";
        return 1;
    }

    csv << "Levels,Window_Size,SNR_In_dB,SNR_Out_dB,SNR_Increase_dB,Avg_BPM,BPM_Mean_Error\n";
    csv << std::fixed << std::setprecision(4);

    std::cout << "16-Bit Q5.11 Fixed-Point DSE | Ground Truth: " << TRUE_BPM << " BPM | Input SNR: "
              << std::fixed << std::setprecision(2) << results[0].snr_in_db << " dB\n";
    std::cout << "--------------------------------------------------------------------------\n";
    std::cout << std::setw(8)  << "Levels"
              << std::setw(10) << "Window"
              << std::setw(12) << "SNR_in(dB)"
              << std::setw(13) << "SNR_out(dB)"
              << std::setw(14) << "SNR_red(dB)"
              << std::setw(10) << "Avg_BPM"
              << std::setw(12) << "BPM_MAE\n";
    std::cout << "--------------------------------------------------------------------------\n";

    for (size_t i = 0; i < results.size(); i++) {
        const DSEResult& r = results[i];
        csv << r.levels << ","
            << r.window_size << ","
            << r.snr_in_db << ","
            << r.snr_out_db << ","
            << r.snr_imp_db << ","
            << r.avg_bpm << ","
            << r.bpm_mean_error << "\n";

        std::cout << std::setw(8)  << r.levels
                  << std::setw(10) << r.window_size
                  << std::setw(12) << r.snr_in_db
                  << std::setw(13) << r.snr_out_db
                  << std::setw(14) << r.snr_imp_db
                  << std::setw(10) << r.avg_bpm
                  << std::setw(12) << r.bpm_mean_error << "\n";
    }

    csv.close();
    std::cout << "--------------------------------------------------------------------------\n";
    std::cout << "Saved results to dse_results_16bit.csv\n";
    return 0;
}