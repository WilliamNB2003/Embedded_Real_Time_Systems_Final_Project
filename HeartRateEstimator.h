#ifndef HEART_RATE_ESTIMATOR_H
#define HEART_RATE_ESTIMATOR_H

#include <stdint.h>
#include "config.h"

class HeartRateEstimator {
public:
    HeartRateEstimator();

    void reset();
    int16_t process(
        const int32_t mwi_in[PL_STORAGE_SIZE],
        const int16_t clean_ecg[PL_STORAGE_SIZE]
    );

private:
    static const int INIT_SAMPLES        = 2 * SAMPLE_RATE_HZ; // 2.0 s warm-up
    static const int REFRACTORY_SAMPLES  = 75;                 // 300 ms at 250 Hz
    static const int SEARCH_BACK_SAMPLES = 35;                 // 140 ms at 250 Hz

    bool    initialized_;
    int32_t init_max_;
    int32_t spki_;
    int32_t npki_;
    int32_t threshold_1_;

    int64_t global_idx_;
    int64_t last_qrs_idx_;
    int64_t last_r_peak_idx_;

    int32_t mwi_prev2_;
    int32_t mwi_prev1_;
    int16_t ecg_ring_[64];

    int32_t rr_samples_[3];
    int     rr_count_;
    int16_t current_bpm_;
};

#endif // HEART_RATE_ESTIMATOR_H
