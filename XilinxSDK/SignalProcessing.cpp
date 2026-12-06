#include "SignalProcessing.h"

SignalProcessing::SignalProcessing(IPLBridge &pl_bridge)
    : dwt_(pl_bridge) {}

void SignalProcessing::reset() {
    pan_tompkins_.reset();
    hr_estimator_.reset();
}

void SignalProcessing::write_sample(int slot, int sample_idx, int16_t sample) {
    dwt_.write_sample(slot, sample_idx, sample);
}

void SignalProcessing::process_window(
    int oldest_slot,
    int16_t clean_ecg[PL_STORAGE_SIZE],
    int16_t &current_bpm
) {
    // 1. Forward DWT on PL
    dwt_.forward_dwt(oldest_slot);

    // 2. Adaptive wavelet thresholds on PS
    dwt_.calculate_thresholds();

    // 3. Thresholding and Inverse DWT on PL
    dwt_.apply_threshold_and_inverse_dwt(oldest_slot, clean_ecg);

    // 4. Pan-Tompkins filtering on PS
    pan_tompkins_.process(clean_ecg, mwi_output_);

    // 5. Heart rate estimation on PS
    current_bpm = hr_estimator_.process(mwi_output_, clean_ecg);
}