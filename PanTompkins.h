#ifndef PAN_TOMPKINS_H
#define PAN_TOMPKINS_H

#include <stdint.h>
#include "config.h"

class PanTompkins {
public:
    PanTompkins();

    void reset();
    void process(const int16_t clean_ecg[PL_STORAGE_SIZE], int32_t mwi_out[PL_STORAGE_SIZE]);

private:
    static const int WINDOW_LEN = 20; // 80 ms at 250 Hz

    int16_t prev_ecg_[4];
    int32_t sq_ring_[WINDOW_LEN];
    int     ring_idx_;
    int64_t running_sum_;
    int64_t total_samples_;
};

#endif // PAN_TOMPKINS_H
