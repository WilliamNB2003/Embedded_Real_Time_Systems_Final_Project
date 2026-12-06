#include <stddef.h>
#include "Communication.h"
#include "xparameters.h"
#include "xparameters_ps.h"
#include "xstatus.h"
#include "xil_exception.h"
#include "xuartps_hw.h"

// PS7_UART_1 is the USB-UART on Zybo (BaseAddr 0xE0001000, Device ID 0, IRQ 82)
#define UART_DEVICE_ID XPAR_XUARTPS_0_DEVICE_ID
#define UART_INTR_ID   XPAR_PS7_UART_1_INTR
#define GIC_DEVICE_ID  XPAR_SCUGIC_SINGLE_DEVICE_ID

Communication::Communication()
    : head_(0U), tail_(0U), overflow_count_(0U), low_byte_(0U), has_low_byte_(false) {}

bool Communication::init() {
    // 1. Initialize UART1 (USB-UART) at 115200 8N1
    XUartPs_Config *uart_cfg = XUartPs_LookupConfig(UART_DEVICE_ID);
    if (uart_cfg == NULL) {
        return false;
    }

    int status = XUartPs_CfgInitialize(&uart_, uart_cfg, uart_cfg->BaseAddress);
    if (status != XST_SUCCESS) {
        return false;
    }

    XUartPsFormat uart_fmt;
    uart_fmt.BaudRate = UART_BAUDRATE;
    uart_fmt.DataBits = XUARTPS_FORMAT_8_BITS;
    uart_fmt.Parity   = XUARTPS_FORMAT_NO_PARITY;
    uart_fmt.StopBits = XUARTPS_FORMAT_1_STOP_BIT;
    if (XUartPs_SetDataFormat(&uart_, &uart_fmt) != XST_SUCCESS) {
        return false;
    }

    XUartPs_SetOperMode(&uart_, XUARTPS_OPER_MODE_NORMAL);

    // Trigger RX interrupt every 2 bytes (= one complete 16-bit ECG sample)
    XUartPs_SetFifoThreshold(&uart_, 2U);
    XUartPs_SetRecvTimeout(&uart_, 4U);

    // Flush any stale bytes and clear pending flags
    u32 base = uart_.Config.BaseAddress;
    while (XUartPs_IsReceiveData(base)) {
        (void)XUartPs_ReadReg(base, XUARTPS_FIFO_OFFSET);
    }
    XUartPs_WriteReg(base, XUARTPS_ISR_OFFSET, 0xFFFFFFFFU);

    // 2. Initialize SCU GIC and connect UART1 RX ISR to this instance
    XScuGic_Config *gic_cfg = XScuGic_LookupConfig(GIC_DEVICE_ID);
    if (gic_cfg == NULL) {
        return false;
    }

    status = XScuGic_CfgInitialize(&gic_, gic_cfg, gic_cfg->CpuBaseAddress);
    if (status != XST_SUCCESS) {
        return false;
    }

    Xil_ExceptionInit();
    Xil_ExceptionRegisterHandler(
        XIL_EXCEPTION_ID_INT,
        reinterpret_cast<Xil_ExceptionHandler>(XScuGic_InterruptHandler),
        &gic_
    );

    status = XScuGic_Connect(
        &gic_,
        UART_INTR_ID,
        reinterpret_cast<Xil_ExceptionHandler>(&Communication::uart_rx_isr),
        this
    );
    if (status != XST_SUCCESS) {
        return false;
    }

    XScuGic_Enable(&gic_, UART_INTR_ID);

    // Enable RX FIFO trigger (2 bytes), RX full, and RX timeout interrupts
    XUartPs_SetInterruptMask(
        &uart_,
        XUARTPS_IXR_RXOVR | XUARTPS_IXR_RXFULL | XUARTPS_IXR_TOUT
    );

    Xil_ExceptionEnable();
    return true;
}

void Communication::uart_rx_isr(void *callback_ref) {
    Communication *self = static_cast<Communication *>(callback_ref);
    self->handle_rx_interrupt();
}

void Communication::handle_rx_interrupt() {
    u32 base = uart_.Config.BaseAddress;

    // Read and clear interrupt status bits (write-1-to-clear)
    u32 isr_status = XUartPs_ReadReg(base, XUARTPS_ISR_OFFSET);
    XUartPs_WriteReg(base, XUARTPS_ISR_OFFSET, isr_status);

    // Drain hardware RX FIFO, pair 2 little-endian bytes, and push directly to PS_buffer
    while (XUartPs_IsReceiveData(base)) {
        uint8_t byte = static_cast<uint8_t>(XUartPs_ReadReg(base, XUARTPS_FIFO_OFFSET));

        if (!has_low_byte_) {
            low_byte_     = byte;
            has_low_byte_ = true;
        } else {
            has_low_byte_ = false;
            uint16_t raw  = static_cast<uint16_t>(low_byte_) |
                            (static_cast<uint16_t>(byte) << 8);
            int16_t sample = static_cast<int16_t>(raw);

            uint32_t next_head = (head_ + 1U) & PS_BUFFER_MASK;
            if (next_head != tail_) {
                ps_buffer_[head_] = sample;
                head_ = next_head;
            } else {
                overflow_count_++;
            }
        }
    }
}

bool Communication::has_samples() const {
    return head_ != tail_;
}

uint32_t Communication::get_overflow_count() const {
    return overflow_count_;
}

bool Communication::pop_sample(int16_t &out_sample) {
    if (tail_ == head_) {
        return false;
    }
    out_sample = ps_buffer_[tail_];
    tail_ = (tail_ + 1U) & PS_BUFFER_MASK;
    return true;
}

void Communication::send_byte(uint8_t byte) {
    u32 base = uart_.Config.BaseAddress;
    while (XUartPs_IsTransmitFull(base)) {
        // RX ISR remains active while waiting for TX FIFO space
    }
    XUartPs_WriteReg(base, XUARTPS_FIFO_OFFSET, static_cast<u32>(byte));
}

void Communication::send_window(const int16_t clean_ecg[PL_STORAGE_SIZE], int16_t current_bpm) {
    send_byte(SYNC_BYTE_0);
    send_byte(SYNC_BYTE_1);

    for (int i = 0; i < PL_STORAGE_SIZE; i++) {
        uint16_t u = static_cast<uint16_t>(clean_ecg[i]);
        send_byte(static_cast<uint8_t>(u & 0xFFU));
        send_byte(static_cast<uint8_t>((u >> 8) & 0xFFU));
    }

    uint16_t hr_u = static_cast<uint16_t>(current_bpm);
    send_byte(static_cast<uint8_t>(hr_u & 0xFFU));
    send_byte(static_cast<uint8_t>((hr_u >> 8) & 0xFFU));

    uint32_t ovf_snapshot = overflow_count_;
    uint16_t dropped = (ovf_snapshot > 0xFFFFU) ? 0xFFFFU : static_cast<uint16_t>(ovf_snapshot);
    send_byte(static_cast<uint8_t>(dropped & 0xFFU));
    send_byte(static_cast<uint8_t>((dropped >> 8) & 0xFFU));
}