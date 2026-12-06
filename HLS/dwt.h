#ifndef __DWT_H__
#define __DWT_H__

#include <stdint.h>

// Uncomment this line to compare TB vs HW C-model and/or RTL
#define HW_COSIM

// ---------------------------------
// Configurable DWT Parameters
// ---------------------------------
// DWT_LEVELS = 8 -> valid WINDOW_SIZE: 256, 512, 1024, ...
// DWT_LEVELS = 4 -> valid WINDOW_SIZE: 16, 32, 64, 128, 256, ...
#define DWT_LEVELS 8
#define WINDOW_SIZE 256

// Compile-time validation (C++98 / Vivado HLS 2017.2 compatible)
#if (DWT_LEVELS != 4) && (DWT_LEVELS != 8)
#error "DWT_LEVELS must be either 4 or 8."
#endif

#if ((WINDOW_SIZE) & ((WINDOW_SIZE) - 1)) != 0
#error "WINDOW_SIZE must be a power of 2."
#endif

#if (WINDOW_SIZE) < (1 << (DWT_LEVELS))
#error "WINDOW_SIZE must be >= 2^DWT_LEVELS (16 for 4 levels, 256 for 8 levels)."
#endif



// ---------------------------------
// Derived Buffer Sizes
// ---------------------------------
#define PL_STORAGE_SIZE (WINDOW_SIZE / 2)
#define DETAIL2_SIZE    (WINDOW_SIZE / 4)
#define DETAIL3_SIZE    (WINDOW_SIZE / 8)
#define DETAIL4_SIZE    (WINDOW_SIZE / 16)

// Internal static subband buffer sizes
#define A4_SIZE (WINDOW_SIZE / 16)
#define D5_SIZE ((WINDOW_SIZE >= 32)  ? (WINDOW_SIZE / 32)  : 1)
#define D6_SIZE ((WINDOW_SIZE >= 64)  ? (WINDOW_SIZE / 64)  : 1)
#define D7_SIZE ((WINDOW_SIZE >= 128) ? (WINDOW_SIZE / 128) : 1)
#define D8_SIZE ((WINDOW_SIZE >= 256) ? (WINDOW_SIZE / 256) : 1)

// ---------------------------------
// Dynamic Loop Tripcount Calculations for Vivado HLS
// ---------------------------------
// Using an enum so Vivado HLS's pragma-to-intrinsic lowering resolves the symbols
enum {
    FWD_N_TRIP_MIN = (WINDOW_SIZE >> DWT_LEVELS),
    FWD_N_TRIP_MAX = (WINDOW_SIZE >> 1),
    FWD_N_TRIP_AVG = (((WINDOW_SIZE) - ((WINDOW_SIZE) >> (DWT_LEVELS))) / (DWT_LEVELS)),

    INV_N_TRIP_MIN = (WINDOW_SIZE >> (DWT_LEVELS - 1)),
    INV_N_TRIP_MAX = (WINDOW_SIZE),
    INV_N_TRIP_AVG = ((((WINDOW_SIZE) << 1) - ((WINDOW_SIZE) >> ((DWT_LEVELS) - 1))) / (DWT_LEVELS))
};
// ---------------------------------
// Data Types (16-bit Q5.11 fixed-point)
// ---------------------------------
typedef int16_t dwt_data_t;

inline dwt_data_t saturate_int16(int32_t val) {
    if (val > 32767)  return 32767;
    if (val < -32768) return -32768;
    return static_cast<dwt_data_t>(val);
}

// Prototype of top-level function for C-synthesis
void DWT_calculations(
    const int16_t PL_storage[2][PL_STORAGE_SIZE],
    int oldest_storage_idx,
    const int16_t thresholds[3],
    uint8_t inverse,
    int16_t output[PL_STORAGE_SIZE],
    int16_t detail_coefficient2[WINDOW_SIZE / 4],
    int16_t detail_coefficient3[WINDOW_SIZE / 8],
    int16_t detail_coefficient4[WINDOW_SIZE / 16]
);

#endif // __DWT_H__
