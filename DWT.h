#ifndef DWT_H
#define DWT_H

#include <stdint.h>
#include "config.h"
#include "IPLBridge.h"

class DWT {
public:
    explicit DWT(IPLBridge &pl_bridge);

    void write_sample(int slot, int sample_idx, int16_t sample);
    void forward_dwt(int oldest_slot);
    void calculate_thresholds();
    void apply_threshold_and_inverse_dwt(int oldest_slot, int16_t clean_ecg[PL_STORAGE_SIZE]);

private:
    IPLBridge &pl_bridge_;

    int16_t detail2_[DETAIL2_SIZE];
    int16_t detail3_[DETAIL3_SIZE];
    int16_t detail4_[DETAIL4_SIZE];
    int16_t thresholds_[3];

    static void insertion_sort(int32_t *arr, int len);
    static int32_t compute_abs_median(const int16_t *arr, int len);
};

#endif // DWT_H