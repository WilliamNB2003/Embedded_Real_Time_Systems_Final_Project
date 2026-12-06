#ifndef COMMUNICATION_H
#define COMMUNICATION_H

#include <stdint.h>
#include "xscugic.h"
#include "xuartps.h"
#include "config.h"

class Communication {
public:
    Communication();

    bool init();

    // Pop one 16-bit Q5.11 ECG sample from PS_buffer (returns false if empty)
    bool pop_sample(int16_t &out_sample);
    bool has_samples() const;
    uint32_t get_overflow_count() const;

    // Send [0xAA, 0x55] + 128 clean ECG samples + 1 HR value + 1 uint16_t dropped sample count
    void send_window(const int16_t clean_ecg[PL_STORAGE_SIZE], int16_t current_bpm);

private:
    XUartPs uart_;
    XScuGic gic_;

    // Single circular buffer storing 16-bit samples filled directly by UART RX ISR
    volatile int16_t  ps_buffer_[PS_BUFFER_SIZE];
    volatile uint32_t head_;
    volatile uint32_t tail_;
    volatile uint32_t overflow_count_;

    // Byte-pairing state inside ISR (handles 2-byte little-endian samples safely)
    uint8_t low_byte_;
    bool    has_low_byte_;

    void send_byte(uint8_t byte);
    void handle_rx_interrupt();
    static void uart_rx_isr(void *callback_ref);
};

#endif // COMMUNICATION_H