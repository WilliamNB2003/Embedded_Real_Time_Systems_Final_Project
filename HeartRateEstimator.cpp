#include "HeartRateEstimator.h"

HeartRateEstimator::HeartRateEstimator() {
    reset();
}

void HeartRateEstimator::reset() {
    initialized_     = false;
    init_max_        = 0;
    spki_            = 0;
    npki_            = 0;
    threshold_1_     = 0;

    global_idx_      = 0;
    last_qrs_idx_    = -REFRACTORY_SAMPLES;
    last_r_peak_idx_ = -1;

    mwi_prev2_       = 0;
    mwi_prev1_       = 0;
    for (int i = 0; i < 64; i++) {
        ecg_ring_[i] = 0;
    }
    for (int i = 0; i < 3; i++) {
        rr_samples_[i] = 0;
    }

    rr_count_    = 0;
    current_bpm_ = 0;
}

int16_t HeartRateEstimator::process(
    const int32_t mwi_in[PL_STORAGE_SIZE],
    const int16_t clean_ecg[PL_STORAGE_SIZE]
) {
    static const int64_t BPM_NUMERATOR =
        static_cast<int64_t>(60) * SAMPLE_RATE_HZ * (static_cast<int64_t>(1) << HR_FRAC_BITS);

    for (int i = 0; i < PL_STORAGE_SIZE; i++) {
        int32_t curr_mwi = mwi_in[i];
        ecg_ring_[global_idx_ & 63] = clean_ecg[i];

        if (!initialized_) {
            if (curr_mwi > init_max_) {
                init_max_ = curr_mwi;
            }
            if (global_idx_ >= INIT_SAMPLES - 1) {
                spki_        = init_max_ >> 2;               // 0.25 * init_max
                npki_        = init_max_ / 20;               // 0.05 * init_max
                threshold_1_ = npki_ + ((spki_ - npki_) >> 2);
                initialized_ = true;
            }

            mwi_prev2_ = mwi_prev1_;
            mwi_prev1_ = curr_mwi;
            global_idx_++;
            continue;
        }

        if (global_idx_ >= 2) {
            int64_t peak_idx = global_idx_ - 1;

            if (mwi_prev1_ > mwi_prev2_ && mwi_prev1_ >= curr_mwi) {
                if ((peak_idx - last_qrs_idx_) >= REFRACTORY_SAMPLES) {
                    if (mwi_prev1_ > threshold_1_) {
                        spki_ = static_cast<int32_t>((static_cast<int64_t>(mwi_prev1_) + static_cast<int64_t>(7) * spki_) >> 3);

                        int64_t start_search = peak_idx - SEARCH_BACK_SAMPLES;
                        if (start_search < 0) {
                            start_search = 0;
                        }

                        int64_t true_r_idx = start_search;
                        int16_t max_r_val = ecg_ring_[start_search & 63];
                        for (int64_t idx = start_search + 1; idx <= peak_idx; idx++) {
                            int16_t val = ecg_ring_[idx & 63];
                            if (val > max_r_val) {
                                max_r_val = val;
                                true_r_idx = idx;
                            }
                        }

                        if (last_r_peak_idx_ >= 0) {
                            int32_t rr = static_cast<int32_t>(true_r_idx - last_r_peak_idx_);
                            if (rr > 0) {
                                rr_samples_[rr_count_ % 3] = rr;
                                rr_count_++;

                                int num_to_avg = (rr_count_ < 3) ? rr_count_ : 3;
                                int64_t bpm_sum_q9_7 = 0;
                                for (int k = 0; k < num_to_avg; k++) {
                                    bpm_sum_q9_7 += BPM_NUMERATOR / rr_samples_[k];
                                }
                                current_bpm_ = saturate_int16(bpm_sum_q9_7 / num_to_avg);
                            }
                        }

                        last_r_peak_idx_ = true_r_idx;
                        last_qrs_idx_    = peak_idx;
                    } else {
                        npki_ = static_cast<int32_t>((static_cast<int64_t>(mwi_prev1_) + static_cast<int64_t>(7) * npki_) >> 3);
                    }

                    threshold_1_ = npki_ + ((spki_ - npki_) >> 2);
                }
            }
        }

        mwi_prev2_ = mwi_prev1_;
        mwi_prev1_ = curr_mwi;
        global_idx_++;
    }

    return current_bpm_;
}
