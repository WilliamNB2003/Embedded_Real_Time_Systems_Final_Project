#include "dwt.h"

void DWT_calculations(
    const int16_t PL_storage[2][PL_STORAGE_SIZE],
    int oldest_storage_idx,
    const int16_t thresholds[3],
    uint8_t inverse,
    int16_t output[PL_STORAGE_SIZE],
    int16_t detail_coefficient2[WINDOW_SIZE / 4],
    int16_t detail_coefficient3[WINDOW_SIZE / 8],
    int16_t detail_coefficient4[WINDOW_SIZE / 16]
) {
    // Daubechies 4 (8-tap) filter coefficients quantized to Q1.15 (scaled by 2^15 = 32768)
    static const int16_t DWT_G[8] = {
         7549,  23424,  20673,   -917,
        -6129,   1011,   1078,   -347
    };

    static const int16_t DWT_H[8] = {
         -347,  -1078,   1011,   6129,
         -917, -20673,  23424,  -7549
    };

    static dwt_data_t a4[A4_SIZE]; // Used when DWT_LEVELS == 4
    static dwt_data_t d5[D5_SIZE]; // Used when DWT_LEVELS == 8
    static dwt_data_t d6[D6_SIZE];
    static dwt_data_t d7[D7_SIZE];
    static dwt_data_t d8[D8_SIZE];

    const int coeff_frac_bits = 15;
    const int32_t round_bias = 1LL << (coeff_frac_bits - 1);
    const int trim = WINDOW_SIZE / 4;

    dwt_data_t buf_a[WINDOW_SIZE];
    dwt_data_t buf_b[WINDOW_SIZE];

    if (inverse == 0) {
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
                #pragma HLS LOOP_TRIPCOUNT min=FWD_N_TRIP_MIN max=FWD_N_TRIP_MAX avg=FWD_N_TRIP_AVG
            	int32_t acc_a = 0;
				int32_t acc_d = 0;

				FWD_K: for (int k = 0; k < 8; k++) {
					int x_idx = (2 * n + k) & in_mask;
					dwt_data_t x_val = ((level & 1) == 0) ? buf_a[x_idx] : buf_b[x_idx];
					int32_t prod_a = static_cast<int32_t>(x_val) * static_cast<int32_t>(DWT_G[k]);
					int32_t prod_d = static_cast<int32_t>(x_val) * static_cast<int32_t>(DWT_H[k]);
					#pragma HLS RESOURCE variable=prod_a core=MulnS latency=2
					#pragma HLS RESOURCE variable=prod_d core=MulnS latency=2
					acc_a += prod_a;
					acc_d += prod_d;
				}

				dwt_data_t res_a = static_cast<dwt_data_t>((acc_a + round_bias) >> coeff_frac_bits);
				dwt_data_t res_d = static_cast<dwt_data_t>((acc_d + round_bias) >> coeff_frac_bits);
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
                #pragma HLS LOOP_TRIPCOUNT min=INV_N_TRIP_MIN max=INV_N_TRIP_MAX avg=INV_N_TRIP_AVG
                int32_t acc = 0;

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

                        int32_t prod_a = static_cast<int32_t>(a_val) * static_cast<int32_t>(DWT_G[k]);
                        int32_t prod_d = static_cast<int32_t>(d_val) * static_cast<int32_t>(DWT_H[k]);
                        #pragma HLS RESOURCE variable=prod_a core=MulnS latency=2
                        #pragma HLS RESOURCE variable=prod_d core=MulnS latency=2
                        acc += prod_a + prod_d;
                    }
                }

                dwt_data_t res = static_cast<dwt_data_t>((acc + round_bias) >> coeff_frac_bits);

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
