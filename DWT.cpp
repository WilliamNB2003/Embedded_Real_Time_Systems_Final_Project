#include "DWT.h"

DWT::DWT(IPLBridge &pl_bridge) : pl_bridge_(pl_bridge) {
    thresholds_[0] = 0;
    thresholds_[1] = 0;
    thresholds_[2] = 0;
}

void DWT::write_sample(int slot, int sample_idx, int16_t sample) {
    pl_bridge_.write_sample(slot, sample_idx, sample);
}

void DWT::forward_dwt(int oldest_slot) {
    pl_bridge_.run_forward_dwt(oldest_slot, detail2_, detail3_, detail4_);
}

void DWT::calculate_thresholds() {
    // Precomputed Q20.12 fixed-point multipliers (in int32_t) for WINDOW_SIZE = 256:
    //   round((1.2 / 0.6745) * sqrt(2 * ln(256)) * 4096) = 24268
    //   round((0.8 / 0.6745) * sqrt(2 * ln(256)) * 4096) = 16179
    static const int     MULT_FRAC_BITS = 12;
    static const int64_t MULT_ROUND     = static_cast<int64_t>(1) << (MULT_FRAC_BITS - 1);
    static const int32_t MULT_D2        = 24268;
    static const int32_t MULT_D34       = 16179;

    int32_t med2 = compute_abs_median(detail2_, DETAIL2_SIZE);
    int32_t med3 = compute_abs_median(detail3_, DETAIL3_SIZE);
    int32_t med4 = compute_abs_median(detail4_, DETAIL4_SIZE);

    thresholds_[0] = saturate_int16((static_cast<int64_t>(med2) * MULT_D2  + MULT_ROUND) >> MULT_FRAC_BITS);
    thresholds_[1] = saturate_int16((static_cast<int64_t>(med3) * MULT_D34 + MULT_ROUND) >> MULT_FRAC_BITS);
    thresholds_[2] = saturate_int16((static_cast<int64_t>(med4) * MULT_D34 + MULT_ROUND) >> MULT_FRAC_BITS);
}

void DWT::apply_threshold_and_inverse_dwt(int oldest_slot, int16_t clean_ecg[PL_STORAGE_SIZE]) {
    pl_bridge_.run_inverse_dwt(oldest_slot, thresholds_, clean_ecg);
}

void DWT::insertion_sort(int32_t *arr, int len) {
    for (int i = 1; i < len; i++) {
        int32_t key = arr[i];
        int j = i - 1;
        while (j >= 0 && arr[j] > key) {
            arr[j + 1] = arr[j];
            j--;
        }
        arr[j + 1] = key;
    }
}

int32_t DWT::compute_abs_median(const int16_t *arr, int len) {
    int32_t abs_vals[DETAIL2_SIZE];
    for (int i = 0; i < len; i++) {
        int32_t v = static_cast<int32_t>(arr[i]);
        abs_vals[i] = (v < 0) ? -v : v;
    }

    insertion_sort(abs_vals, len);

    int mid = len / 2;
    if ((len & 1) == 1) {
        return abs_vals[mid];
    }
    return (abs_vals[mid - 1] + abs_vals[mid]) >> 1;
}