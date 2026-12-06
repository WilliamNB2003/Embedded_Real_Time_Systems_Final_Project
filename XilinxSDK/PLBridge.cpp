#include "PLBridge.h"
#include "xparameters.h"
#include "xstatus.h"

PLBridge::PLBridge() : even_sample_(0) {}

bool PLBridge::init() {
    int status = XDwt_calculations_Initialize(&dwt_ip_, XPAR_XDWT_CALCULATIONS_0_DEVICE_ID);
    if (status != XST_SUCCESS) {
        return false;
    }

    XDwt_calculations_DisableAutoRestart(&dwt_ip_);
    XDwt_calculations_InterruptGlobalDisable(&dwt_ip_);
    return true;
}

void PLBridge::write_sample(int slot, int sample_idx, int16_t sample) {
    // AXI4-Lite packs two 16-bit samples per 32-bit word:
    //   even index -> bits [15:0], odd index -> bits [31:16]
    if ((sample_idx & 1) == 0) {
        even_sample_ = sample;
    } else {
        uint16_t lo = static_cast<uint16_t>(even_sample_);
        uint16_t hi = static_cast<uint16_t>(sample);
        int word = static_cast<int>(static_cast<uint32_t>(lo) | (static_cast<uint32_t>(hi) << 16));

        int word_offset = slot * PL_STORAGE_WORDS + (sample_idx >> 1);
        XDwt_calculations_Write_PL_storage_Words(&dwt_ip_, word_offset, &word, 1);
    }
}

void PLBridge::run_forward_dwt(
    int oldest_slot,
    int16_t detail2[DETAIL2_SIZE],
    int16_t detail3[DETAIL3_SIZE],
    int16_t detail4[DETAIL4_SIZE]
) {
    XDwt_calculations_Set_oldest_storage_idx(&dwt_ip_, static_cast<u32>(oldest_slot));
    XDwt_calculations_Set_inverse(&dwt_ip_, 0U);
    XDwt_calculations_Start(&dwt_ip_);

    while (!XDwt_calculations_IsDone(&dwt_ip_)) {
        // UART RX ISR continues buffering incoming samples while PL computes
    }

    XDwt_calculations_Read_detail_coefficient2_Words(&dwt_ip_, 0, word_buf_, DETAIL2_WORDS);
    unpack_words_to_i16(word_buf_, DETAIL2_SIZE, detail2);

    XDwt_calculations_Read_detail_coefficient3_Words(&dwt_ip_, 0, word_buf_, DETAIL3_WORDS);
    unpack_words_to_i16(word_buf_, DETAIL3_SIZE, detail3);

    XDwt_calculations_Read_detail_coefficient4_Words(&dwt_ip_, 0, word_buf_, DETAIL4_WORDS);
    unpack_words_to_i16(word_buf_, DETAIL4_SIZE, detail4);
}

void PLBridge::run_inverse_dwt(
    int oldest_slot,
    const int16_t thresholds[3],
    int16_t clean_ecg[PL_STORAGE_SIZE]
) {
    pack_i16_to_words(thresholds, 3, word_buf_);
    XDwt_calculations_Write_thresholds_Words(&dwt_ip_, 0, word_buf_, THRESHOLD_WORDS);

    XDwt_calculations_Set_oldest_storage_idx(&dwt_ip_, static_cast<u32>(oldest_slot));
    XDwt_calculations_Set_inverse(&dwt_ip_, 1U);
    XDwt_calculations_Start(&dwt_ip_);

    while (!XDwt_calculations_IsDone(&dwt_ip_)) {
        // UART RX ISR continues buffering incoming samples while PL computes
    }

    XDwt_calculations_Read_output_r_Words(&dwt_ip_, 0, word_buf_, PL_STORAGE_WORDS);
    unpack_words_to_i16(word_buf_, PL_STORAGE_SIZE, clean_ecg);
}

void PLBridge::pack_i16_to_words(const int16_t *src, int num_elems, int *dst_words) {
    int num_words = (num_elems + 1) / 2;
    for (int w = 0; w < num_words; w++) {
        uint16_t lo = static_cast<uint16_t>(src[2 * w]);
        uint16_t hi = (2 * w + 1 < num_elems) ? static_cast<uint16_t>(src[2 * w + 1]) : 0U;
        uint32_t packed = static_cast<uint32_t>(lo) | (static_cast<uint32_t>(hi) << 16);
        dst_words[w] = static_cast<int>(packed);
    }
}

void PLBridge::unpack_words_to_i16(const int *src_words, int num_elems, int16_t *dst) {
    int num_words = (num_elems + 1) / 2;
    for (int w = 0; w < num_words; w++) {
        uint32_t packed = static_cast<uint32_t>(src_words[w]);
        dst[2 * w] = static_cast<int16_t>(packed & 0xFFFFU);
        if (2 * w + 1 < num_elems) {
            dst[2 * w + 1] = static_cast<int16_t>((packed >> 16) & 0xFFFFU);
        }
    }
}