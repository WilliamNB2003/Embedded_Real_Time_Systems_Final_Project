#include "config.h"
#include "PLBridge.h"
#include "SignalProcessing.h"
#include "Communication.h"

int main() {
    PLBridge pl_bridge;
    if (!pl_bridge.init()) {
        return -1;
    }

    Communication comm;
    if (!comm.init()) {
        return -1;
    }

    SignalProcessing dsp(pl_bridge);
    dsp.reset();

    // Superloop state machine (mirrors full_ecg_16_bit.cpp)
    ZyboState state = Idle;

    int16_t clean_ecg[PL_STORAGE_SIZE];
    int16_t current_bpm = 0;

    int  num_samples_in_slot = 0;
    int  current_slot        = 0;
    while (1) {
        switch (state) {
            case Idle: {
                int16_t sample;
                if (comm.pop_sample(sample)) {
                    dsp.write_sample(current_slot, num_samples_in_slot, sample);
                    num_samples_in_slot++;

                    if (num_samples_in_slot >= PL_STORAGE_SIZE) {
                        num_samples_in_slot = 0;
                        current_slot = (current_slot == 0) ? 1 : 0;

                        if (first_slot_fill) {
                            first_slot_fill = false;
                        } else {
                            oldest_slot = current_slot;
                            state = Processing_Signal;
                        }
                    }
                }
                break;
            }

            case Processing_Signal: {
                dsp.process_window(oldest_slot, clean_ecg, current_bpm);
                state = Transmitting_Output;
                break;
            }

            case Transmitting_Output: {
                comm.send_window(clean_ecg, current_bpm);
                state = Emptying_PS_buffer;
                break;
            }

            case Emptying_PS_buffer: {
                int16_t sample;
                if (comm.pop_sample(sample)) {
                    dsp.write_sample(current_slot, num_samples_in_slot, sample);
                    num_samples_in_slot++;

                    if (num_samples_in_slot >= PL_STORAGE_SIZE) {
                        num_samples_in_slot = 0;
                        current_slot = (current_slot == 0) ? 1 : 0;

                        if (first_slot_fill) {
                            first_slot_fill = false;
                        } else {
                            oldest_slot = current_slot;
                            state = Processing_Signal;
                        }
                    }
                } else {
                    state = Idle;
                }
                break;
            }
        }
    }

    return 0;
}