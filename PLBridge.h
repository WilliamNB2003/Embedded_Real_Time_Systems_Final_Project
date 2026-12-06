#ifndef PL_BRIDGE_H
#define PL_BRIDGE_H

#include <stdint.h>
#include "xdwt_calculations.h"
#include "config.h"
#include "IPLBridge.h"

class PLBridge : public IPLBridge {
public:
    PLBridge();

    bool init();

    // Stream one 16-bit sample into PL_storage[slot][sample_idx]
    // (packs pairs of consecutive samples into 32-bit AXI4-Lite words)
    void write_sample(int slot, int sample_idx, int16_t sample);

    // Trigger Forward DWT on PL and read back detail coefficients D2, D3, D4
    void run_forward_dwt(
        int oldest_slot,
        int16_t detail2[DETAIL2_SIZE],
        int16_t detail3[DETAIL3_SIZE],
        int16_t detail4[DETAIL4_SIZE]
    );

    // Write thresholds to PL, trigger Inverse DWT, and read back cleaned ECG
    void run_inverse_dwt(
        int oldest_slot,
        const int16_t thresholds[3],
        int16_t clean_ecg[PL_STORAGE_SIZE]
    );

private:
    XDwt_calculations dwt_ip_;
    int     word_buf_[PL_STORAGE_WORDS];
    int16_t even_sample_;

    static void pack_i16_to_words(const int16_t *src, int num_elems, int *dst_words);
    static void unpack_words_to_i16(const int *src_words, int num_elems, int16_t *dst);
};

#endif // PL_BRIDGE_H