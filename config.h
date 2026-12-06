#ifndef CONFIG_H
#define CONFIG_H

#include <stdint.h>

// ============================================================================
// Signal & DWT Configuration (matches synthesized HLS IP)
// ============================================================================
#define DWT_LEVELS        8
#define WINDOW_SIZE       256
#define PL_STORAGE_SIZE   (WINDOW_SIZE / 2)   // 128 samples per half-window
#define DETAIL2_SIZE      (WINDOW_SIZE / 4)   // 64
#define DETAIL3_SIZE      (WINDOW_SIZE / 8)   // 32
#define DETAIL4_SIZE      (WINDOW_SIZE / 16)  // 16

// AXI4-Lite 32-bit word counts (two 16-bit samples per 32-bit word)
#define PL_STORAGE_WORDS  (PL_STORAGE_SIZE / 2) // 64 words
#define DETAIL2_WORDS     (DETAIL2_SIZE / 2)    // 32 words
#define DETAIL3_WORDS     (DETAIL3_SIZE / 2)    // 16 words
#define DETAIL4_WORDS     (DETAIL4_SIZE / 2)    // 8 words
#define THRESHOLD_WORDS   2                     // 3 x int16_t packed into 2 words

// ============================================================================
// Sampling, Fixed-Point & UART Configuration
// ============================================================================
#define SAMPLE_RATE_HZ    250
#define HR_FRAC_BITS      7                     // Q9.7 BPM format
#define UART_BAUDRATE     115200U

// PS_buffer capacity in 16-bit ECG samples (must be a power of 2)
#define PS_BUFFER_SIZE    2048U
#define PS_BUFFER_MASK    (PS_BUFFER_SIZE - 1U)

// Zybo -> PC window sync header
static const uint8_t SYNC_BYTE_0 = 0xAAU;
static const uint8_t SYNC_BYTE_1 = 0x55U;

// ============================================================================
// Top-Level System State Machine (matches full_ecg_16_bit.cpp)
// ============================================================================
enum ZyboState {
    Idle,
    Processing_Signal,
    Transmitting_Output,
    Emptying_PS_buffer
};

// ============================================================================
// Shared Fixed-Point Helper
// ============================================================================
inline int16_t saturate_int16(int64_t val) {
    if (val > 32767)  return 32767;
    if (val < -32768) return -32768;
    return static_cast<int16_t>(val);
}

#endif // CONFIG_H
