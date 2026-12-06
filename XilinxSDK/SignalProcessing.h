#ifndef SIGNAL_PROCESSING_H
#define SIGNAL_PROCESSING_H

#include <stdint.h>
#include "config.h"
#include "IPLBridge.h"
#include "DWT.h"
#include "PanTompkins.h"
#include "HeartRateEstimator.h"

class SignalProcessing {
public:
    explicit SignalProcessing(IPLBridge &pl_bridge);

    void reset();
    void write_sample(int slot, int sample_idx, int16_t sample);
    void process_window(
        int oldest_slot,
        int16_t clean_ecg[PL_STORAGE_SIZE],
        int16_t &current_bpm
    );

private:
    DWT                dwt_;
    PanTompkins        pan_tompkins_;
    HeartRateEstimator hr_estimator_;
    int32_t            mwi_output_[PL_STORAGE_SIZE];
};

#endif // SIGNAL_PROCESSING_H