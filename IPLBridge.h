#ifndef IPL_BRIDGE_H
#define IPL_BRIDGE_H

#include <stdint.h>
#include "config.h"

class IPLBridge {
public:
    virtual ~IPLBridge() {}

    virtual void write_sample(int slot, int sample_idx, int16_t sample) = 0;
    virtual void run_forward_dwt(
        int oldest_slot,
        int16_t detail2[DETAIL2_SIZE],
        int16_t detail3[DETAIL3_SIZE],
        int16_t detail4[DETAIL4_SIZE]
    ) = 0;
    virtual void run_inverse_dwt(
        int oldest_slot,
        const int16_t thresholds[3],
        int16_t clean_ecg[PL_STORAGE_SIZE]
    ) = 0;
};

#endif