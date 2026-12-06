#include <iostream>
#include <cmath>
#include <algorithm>
#include "dwt.h"

using namespace std;

// ---------------------------------
// Software Reference Helpers (PS-side threshold calculation + golden DWT/IDWT)
// ---------------------------------
static int32_t compute_abs_median_fixed(const dwt_data_t* arr, int len) {
    int32_t abs_vals[DETAIL2_SIZE];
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

static void sw_calculate_thresholds(
    dwt_data_t thresholds[3],
    const dwt_data_t detail_coefficient2[DETAIL2_SIZE],
    const dwt_data_t detail_coefficient3[DETAIL3_SIZE],
    const dwt_data_t detail_coefficient4[DETAIL4_SIZE]
) {
    const int MULT_FRAC_BITS = 12;
    const int64_t MULT_ROUND = 1LL << (MULT_FRAC_BITS - 1);

    const double base = std::sqrt(2.0 * std::log(static_cast<double>(WINDOW_SIZE)));
    const int32_t mult_d2 = static_cast<int32_t>(
        std::floor((1.2 / 0.6745) * base * (1 << MULT_FRAC_BITS) + 0.5)
    );
    const int32_t mult_d34 = static_cast<int32_t>(
        std::floor((0.8 / 0.6745) * base * (1 << MULT_FRAC_BITS) + 0.5)
    );

    int32_t med2 = compute_abs_median_fixed(detail_coefficient2, DETAIL2_SIZE);
    int32_t med3 = compute_abs_median_fixed(detail_coefficient3, DETAIL3_SIZE);
    int32_t med4 = compute_abs_median_fixed(detail_coefficient4, DETAIL4_SIZE);

    thresholds[0] = saturate_int16((static_cast<int64_t>(med2) * mult_d2  + MULT_ROUND) >> MULT_FRAC_BITS);
    thresholds[1] = saturate_int16((static_cast<int64_t>(med3) * mult_d34 + MULT_ROUND) >> MULT_FRAC_BITS);
    thresholds[2] = saturate_int16((static_cast<int64_t>(med4) * mult_d34 + MULT_ROUND) >> MULT_FRAC_BITS);
}

static void sw_DWT_reference(
    const dwt_data_t PL_storage[2][PL_STORAGE_SIZE],
    const int oldest_storage_idx,
    dwt_data_t thresholds[3],
    dwt_data_t output[PL_STORAGE_SIZE],
    dwt_data_t detail2[DETAIL2_SIZE],
    dwt_data_t detail3[DETAIL3_SIZE],
    dwt_data_t detail4[DETAIL4_SIZE]
) {
    static const int16_t DWT_G[8] = {
         7549,  23424,  20673,   -917,
        -6129,   1011,   1078,   -347
    };
    static const int16_t DWT_H[8] = {
         -347,  -1078,   1011,   6129,
         -917, -20673,  23424,  -7549
    };

    const int coeff_frac_bits = 15;
    const int64_t round_bias = 1LL << (coeff_frac_bits - 1);
    const int trim = WINDOW_SIZE / 4;

    dwt_data_t approx[DWT_LEVELS + 1][WINDOW_SIZE];
    dwt_data_t detail[DWT_LEVELS][WINDOW_SIZE];

    // Load window into level 0
    int newest_storage_idx = (oldest_storage_idx == 0) ? 1 : 0;
    for (int i = 0; i < PL_STORAGE_SIZE; i++) {
        approx[0][i] = PL_storage[oldest_storage_idx][i];
        approx[0][i + PL_STORAGE_SIZE] = PL_storage[newest_storage_idx][i];
    }

    // Forward DWT
    int in_len = WINDOW_SIZE;
    for (int level = 0; level < DWT_LEVELS; level++) {
        int out_len = in_len >> 1;
        int in_mask = in_len - 1;
        for (int n = 0; n < out_len; n++) {
            int64_t acc_a = 0;
            int64_t acc_d = 0;
            for (int k = 0; k < 8; k++) {
                int x_idx = (2 * n + k) & in_mask;
                acc_a += static_cast<int64_t>(approx[level][x_idx]) * static_cast<int64_t>(DWT_G[k]);
                acc_d += static_cast<int64_t>(approx[level][x_idx]) * static_cast<int64_t>(DWT_H[k]);
            }
            approx[level + 1][n] = saturate_int16((acc_a + round_bias) >> coeff_frac_bits);
            detail[level][n]     = saturate_int16((acc_d + round_bias) >> coeff_frac_bits);
        }
        in_len = out_len;
    }

    for (int i = 0; i < DETAIL2_SIZE; i++) detail2[i] = detail[1][i];
    for (int i = 0; i < DETAIL3_SIZE; i++) detail3[i] = detail[2][i];
    for (int i = 0; i < DETAIL4_SIZE; i++) detail4[i] = detail[3][i];

    // Calculate thresholds from D2, D3, D4
    sw_calculate_thresholds(thresholds, detail2, detail3, detail4);

    // Inverse DWT with thresholding
    dwt_data_t rec[WINDOW_SIZE];
    dwt_data_t rec_next[WINDOW_SIZE];

    int cur_a_len = WINDOW_SIZE >> DWT_LEVELS;
    for (int i = 0; i < cur_a_len; i++) {
        rec[i] = (DWT_LEVELS == 4) ? approx[DWT_LEVELS][i] : 0;
    }

    int out_len = WINDOW_SIZE >> (DWT_LEVELS - 1);
    for (int level = DWT_LEVELS - 1; level >= 0; level--) {
        int out_mask = out_len - 1;
        for (int n = 0; n < out_len; n++) {
            int64_t acc = 0;
            for (int k = 0; k < 8; k++) {
                int idx = (n - k) & out_mask;
                if ((idx & 1) == 0) {
                    int sub_idx = idx >> 1;
                    dwt_data_t a_val = rec[sub_idx];
                    dwt_data_t d_val = 0;

                    if (level >= 4) {
                        d_val = detail[level][sub_idx];
                    } else if (level == 3) {
                        dwt_data_t val = detail4[sub_idx];
                        dwt_data_t th = thresholds[2];
                        if (val > th)       d_val = static_cast<dwt_data_t>(val - th);
                        else if (val < -th) d_val = static_cast<dwt_data_t>(val + th);
                        else                d_val = 0;
                    } else if (level == 2) {
                        dwt_data_t val = detail3[sub_idx];
                        dwt_data_t th = thresholds[1];
                        if (val > th)       d_val = static_cast<dwt_data_t>(val - th);
                        else if (val < -th) d_val = static_cast<dwt_data_t>(val + th);
                        else                d_val = 0;
                    } else if (level == 1) {
                        dwt_data_t val = detail2[sub_idx];
                        int32_t abs_val = (val < 0) ? -static_cast<int32_t>(val)
                                                    : static_cast<int32_t>(val);
                        d_val = (abs_val <= thresholds[0]) ? static_cast<dwt_data_t>(0) : val;
                    } else {
                        d_val = 0;
                    }

                    acc += static_cast<int64_t>(a_val) * static_cast<int64_t>(DWT_G[k])
                         + static_cast<int64_t>(d_val) * static_cast<int64_t>(DWT_H[k]);
                }
            }
            rec_next[n] = saturate_int16((acc + round_bias) >> coeff_frac_bits);
        }
        for (int n = 0; n < out_len; n++) {
            rec[n] = rec_next[n];
        }
        out_len <<= 1;
    }

    for (int i = 0; i < PL_STORAGE_SIZE; i++) {
        output[i] = rec[trim + i];
    }
}

int main(int argc, char **argv)
{
    (void)argc;
    (void)argv;

    dwt_data_t PL_storage[2][PL_STORAGE_SIZE];

    dwt_data_t sw_thresholds[3] = {0, 0, 0};
    dwt_data_t sw_output[PL_STORAGE_SIZE];
    dwt_data_t sw_detail2[DETAIL2_SIZE];
    dwt_data_t sw_detail3[DETAIL3_SIZE];
    dwt_data_t sw_detail4[DETAIL4_SIZE];

#ifdef HW_COSIM
    dwt_data_t hw_thresholds[3] = {0, 0, 0};
    dwt_data_t hw_output[PL_STORAGE_SIZE];
    dwt_data_t hw_detail2[DETAIL2_SIZE];
    dwt_data_t hw_detail3[DETAIL3_SIZE];
    dwt_data_t hw_detail4[DETAIL4_SIZE];
#endif

    int err_cnt = 0;

    // Generate deterministic synthetic ECG-like test signal in Q5.11 (baseline + QRS spikes + noise)
    const double scale_q5_11 = 2048.0;
    for (int bank = 0; bank < 2; bank++) {
        for (int i = 0; i < PL_STORAGE_SIZE; i++) {
            int idx = bank * PL_STORAGE_SIZE + i;
            double t = static_cast<double>(idx) / 250.0;
            double baseline = 0.25 * std::sin(2.0 * 3.141592653589793 * 0.3 * t);
            double qrs = ((idx % 200) == 100) ? 1.5 : (((idx % 200) == 99 || (idx % 200) == 101) ? -0.35 : 0.0);
            double noise = 0.08 * std::sin(2.0 * 3.141592653589793 * 50.0 * t);
            double sample = baseline + qrs + noise;
            PL_storage[bank][i] = saturate_int16(static_cast<int64_t>(std::floor(sample * scale_q5_11 + 0.5)));
        }
    }

    // Test both ring-buffer orientations (oldest_storage_idx = 0 and 1)
    for (int oldest_idx = 0; oldest_idx < 2; oldest_idx++) {
        // Generate expected SW golden result
        sw_DWT_reference(
            PL_storage, oldest_idx, sw_thresholds,
            sw_output, sw_detail2, sw_detail3, sw_detail4
        );

#ifdef HW_COSIM
        // Step 1: Forward DWT on HLS core
        DWT_calculations(
            PL_storage, oldest_idx, hw_thresholds, 0,
            hw_output, hw_detail2, hw_detail3, hw_detail4
        );

        // Step 2: Calculate thresholds on PS
        sw_calculate_thresholds(hw_thresholds, hw_detail2, hw_detail3, hw_detail4);

        // Step 3: Inverse DWT with thresholding on HLS core
        DWT_calculations(
            PL_storage, oldest_idx, hw_thresholds, 1,
            hw_output, hw_detail2, hw_detail3, hw_detail4
        );

        // Compare detail coefficients
        for (int i = 0; i < DETAIL2_SIZE; i++) {
            if (hw_detail2[i] != sw_detail2[i]) {
                err_cnt++;
                cout << "MISMATCH D2[oldest=" << oldest_idx << ", i=" << i
                     << "]: HW=" << hw_detail2[i] << " SW=" << sw_detail2[i] << endl;
            }
        }
        for (int i = 0; i < DETAIL3_SIZE; i++) {
            if (hw_detail3[i] != sw_detail3[i]) {
                err_cnt++;
                cout << "MISMATCH D3[oldest=" << oldest_idx << ", i=" << i
                     << "]: HW=" << hw_detail3[i] << " SW=" << sw_detail3[i] << endl;
            }
        }
        for (int i = 0; i < DETAIL4_SIZE; i++) {
            if (hw_detail4[i] != sw_detail4[i]) {
                err_cnt++;
                cout << "MISMATCH D4[oldest=" << oldest_idx << ", i=" << i
                     << "]: HW=" << hw_detail4[i] << " SW=" << sw_detail4[i] << endl;
            }
        }

        // Compare reconstructed clean ECG output
        for (int i = 0; i < PL_STORAGE_SIZE; i++) {
            if (hw_output[i] != sw_output[i]) {
                err_cnt++;
                cout << "MISMATCH OUT[oldest=" << oldest_idx << ", i=" << i
                     << "]: HW=" << hw_output[i] << " SW=" << sw_output[i] << endl;
            }
        }
#endif

        cout << "Window (oldest_idx=" << oldest_idx << ") first 8 output samples: {";
        for (int i = 0; i < 8 && i < PL_STORAGE_SIZE; i++) {
#ifdef HW_COSIM
            cout << hw_output[i];
#else
            cout << sw_output[i];
#endif
            if (i < 7 && i < PL_STORAGE_SIZE - 1) cout << ", ";
        }
        cout << "}" << endl;
    }

    cout << "Config: DWT_LEVELS=" << DWT_LEVELS
         << ", WINDOW_SIZE=" << WINDOW_SIZE
         << " | FWD_N tripcount(min/avg/max)=" << FWD_N_TRIP_MIN << "/" << FWD_N_TRIP_AVG << "/" << FWD_N_TRIP_MAX
         << " | INV_N tripcount(min/avg/max)=" << INV_N_TRIP_MIN << "/" << INV_N_TRIP_AVG << "/" << INV_N_TRIP_MAX
         << endl;

#ifdef HW_COSIM
    if (err_cnt)
        cout << "ERROR: " << err_cnt << " mismatches detected!" << endl;
    else
        cout << "Test passed." << endl;
#endif

    return err_cnt;
}
