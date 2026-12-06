#include "PanTompkins.h"

PanTompkins::PanTompkins() {
    reset();
}

void PanTompkins::reset() {
    for (int i = 0; i < 4; i++) {
        prev_ecg_[i] = 0;
    }
    for (int i = 0; i < WINDOW_LEN; i++) {
        sq_ring_[i] = 0;
    }
    ring_idx_      = 0;
    running_sum_   = 0;
    total_samples_ = 0;
}

void PanTompkins::process(const int16_t clean_ecg[PL_STORAGE_SIZE], int32_t mwi_out[PL_STORAGE_SIZE]) {
    for (int i = 0; i < PL_STORAGE_SIZE; i++) {
        int32_t x0 = clean_ecg[i];
        int32_t x1 = (i >= 1) ? clean_ecg[i - 1] : prev_ecg_[3];
        int32_t x3 = (i >= 3) ? clean_ecg[i - 3] : prev_ecg_[1 + i];
        int32_t x4 = (i >= 4) ? clean_ecg[i - 4] : prev_ecg_[i];

        int32_t deriv = 0;
        if (total_samples_ >= 4) {
            deriv = (2 * x0 + x1 - x3 - 2 * x4) / 8;
        }

        int32_t squared = deriv * deriv;

        running_sum_ -= sq_ring_[ring_idx_];
        sq_ring_[ring_idx_] = squared;
        running_sum_ += squared;

        ring_idx_++;
        if (ring_idx_ >= WINDOW_LEN) {
            ring_idx_ = 0;
        }

        mwi_out[i] = static_cast<int32_t>(running_sum_ / WINDOW_LEN);
        total_samples_++;
    }

    for (int k = 0; k < 4; k++) {
        prev_ecg_[k] = clean_ecg[PL_STORAGE_SIZE - 4 + k];
    }
}
