import struct
import sys
import threading
import time
from collections import deque

import numpy as np
import pyqtgraph as pg
import serial
from pyqtgraph.Qt import QtCore, QtGui, QtWidgets


class TypeConverter:
    SIGNAL_SCALE = float(1 << 11)   # Q5.11
    INV_SIGNAL_SCALE = 1.0 / SIGNAL_SCALE
    INV_HR_SCALE = 1.0 / float(1 << 7)  # Q9.7

    @classmethod
    def float_to_q5_11(cls, val: float) -> int:
        q = int(round(val * cls.SIGNAL_SCALE))
        return max(-32768, min(32767, q))

    @classmethod
    def q5_11_to_float(cls, val: int) -> float:
        return float(val) * cls.INV_SIGNAL_SCALE

    @classmethod
    def q9_7_to_float(cls, val: int) -> float:
        return float(val) * cls.INV_HR_SCALE

    @classmethod
    def pack_sample(cls, val: float) -> bytes:
        return struct.pack("<h", cls.float_to_q5_11(val))

    @classmethod
    def unpack_window(cls, raw_bytes: bytes):
        # 256 bytes = 128 ECG samples (Q5.11), 2 bytes = HR (Q9.7), 2 bytes = dropped samples (uint16)
        ecg_raw = struct.unpack("<128h", raw_bytes[:256])
        (hr_raw,) = struct.unpack("<h", raw_bytes[256:258])
        (dropped_samples,) = struct.unpack("<H", raw_bytes[258:260])
        clean_vals = [cls.q5_11_to_float(x) for x in ecg_raw]
        hr_val = cls.q9_7_to_float(hr_raw)
        return clean_vals, hr_val, dropped_samples


class SharedTelemetryState:
    def __init__(self, fs_hz: float = 250.0, history_seconds: float = 10.0):
        self.fs_hz = fs_hz
        self.history_seconds = history_seconds
        maxlen = int(fs_hz * history_seconds)

        self.lock = threading.Lock()
        self.noisy_t = deque(maxlen=maxlen)
        self.noisy_y = deque(maxlen=maxlen)
        self.clean_t = deque(maxlen=maxlen)
        self.clean_y = deque(maxlen=maxlen)
        self.latest_hr = 0.0
        self.clean_sample_idx = 0

        self.pending_window_timestamps = deque()
        self.dropped_samples = 0
        self.max_rtt_ms = 0.0
        self.rtt_sum_ms = 0.0
        self.rtt_count = 0

    def mark_window_sent(self, timestamp: float):
        with self.lock:
            self.pending_window_timestamps.append(timestamp)

    def add_noisy_sample(self, idx: int, val_mv: float):
        with self.lock:
            self.noisy_t.append(idx / self.fs_hz)
            self.noisy_y.append(val_mv)

    def add_clean_window(self, clean_vals, hr_val, dropped_samples: int, recv_time: float):
        with self.lock:
            base = self.clean_sample_idx
            for i, ecg_v in enumerate(clean_vals):
                self.clean_t.append((base + i) / self.fs_hz)
                self.clean_y.append(ecg_v)
            self.latest_hr = hr_val
            self.clean_sample_idx += len(clean_vals)
            self.dropped_samples = dropped_samples

            if self.pending_window_timestamps:
                sent_time = self.pending_window_timestamps.popleft()
                rtt_ms = (recv_time - sent_time) * 1000.0
                if rtt_ms > self.max_rtt_ms:
                    self.max_rtt_ms = rtt_ms
                self.rtt_sum_ms += rtt_ms
                self.rtt_count += 1

    def get_snapshot(self):
        with self.lock:
            avg_rtt_ms = (self.rtt_sum_ms / self.rtt_count) if self.rtt_count > 0 else 0.0
            return (
                np.array(self.noisy_t, dtype=np.float64),
                np.array(self.noisy_y, dtype=np.float64),
                np.array(self.clean_t, dtype=np.float64),
                np.array(self.clean_y, dtype=np.float64),
                self.latest_hr,
                self.dropped_samples,
                self.max_rtt_ms,
                avg_rtt_ms,
            )


class ProducerThread(threading.Thread):
    WINDOW_SAMPLES = 128

    def __init__(
        self,
        ser: serial.Serial,
        state: SharedTelemetryState,
        stop_event: threading.Event,
        input_path: str,
    ):
        super().__init__(daemon=True)
        self.ser = ser
        self.state = state
        self.stop_event = stop_event
        self.input_path = input_path

    def run(self):
        with open(self.input_path, "r") as f:
            samples = [float(tok) for line in f for tok in line.split()]

        interval = 1.0 / self.state.fs_hz
        start_t = time.perf_counter()

        for idx, val in enumerate(samples):
            if self.stop_event.is_set():
                break

            target_t = start_t + idx * interval
            while not self.stop_event.is_set():
                remaining = target_t - time.perf_counter()
                if remaining <= 0.0:
                    break
                if remaining > 0.002:
                    time.sleep(remaining - 0.001)

            if self.stop_event.is_set():
                break

            packet = TypeConverter.pack_sample(val)
            self.ser.write(packet)
            send_time = time.perf_counter()

            if idx >= (2 * self.WINDOW_SAMPLES - 1) and ((idx + 1) % self.WINDOW_SAMPLES == 0):
                self.state.mark_window_sent(send_time)

            self.state.add_noisy_sample(idx, val)


class ConsumerThread(threading.Thread):
    SYNC_HEADER = b"\xaa\x55"
    WINDOW_SAMPLES = 128
    PAYLOAD_BYTES = WINDOW_SAMPLES * 2 + 2 + 2  # 128 * int16_t ecg + int16_t hr + uint16_t dropped

    def __init__(
        self,
        ser: serial.Serial,
        state: SharedTelemetryState,
        stop_event: threading.Event,
    ):
        super().__init__(daemon=True)
        self.ser = ser
        self.state = state
        self.stop_event = stop_event

    def run(self):
        while not self.stop_event.is_set():
            header = self.ser.read_until(self.SYNC_HEADER)
            if not header.endswith(self.SYNC_HEADER):
                continue

            payload = self.ser.read(self.PAYLOAD_BYTES)
            if len(payload) != self.PAYLOAD_BYTES:
                continue

            recv_time = time.perf_counter()
            clean_vals, hr_val, dropped_samples = TypeConverter.unpack_window(payload)
            self.state.add_clean_window(clean_vals, hr_val, dropped_samples, recv_time)


class EcgMonitorWindow(QtWidgets.QMainWindow):
    def __init__(self, state: SharedTelemetryState, stop_event: threading.Event):
        super().__init__()
        self.state = state
        self.stop_event = stop_event

        self.setWindowTitle("Zybo ECG Monitor")
        self.resize(1280, 720)
        pg.setConfigOptions(antialias=True)

        central = QtWidgets.QWidget()
        self.setCentralWidget(central)

        grid = QtWidgets.QGridLayout(central)
        grid.setColumnStretch(0, 80)  # 80% width
        grid.setColumnStretch(1, 20)  # 20% width
        grid.setRowStretch(0, 50)     # 50% height
        grid.setRowStretch(1, 50)     # 50% height

        # Col 0, Row 0: Noisy ECG
        self.noisy_plot = pg.PlotWidget(title="Noisy ECG Signal")
        self.noisy_plot.setBackground("#11161d")
        self.noisy_plot.showGrid(x=True, y=True, alpha=0.25)
        self.noisy_plot.setLabel("left", "Amplitude", units="mV")
        self.noisy_plot.setLabel("bottom", "Time", units="s")
        self.noisy_curve = self.noisy_plot.plot(pen=pg.mkPen("#ff6b6b", width=1.6))
        grid.addWidget(self.noisy_plot, 0, 0)

        # Col 0, Row 1: Clean ECG
        self.clean_plot = pg.PlotWidget(title="Clean ECG Signal")
        self.clean_plot.setBackground("#11161d")
        self.clean_plot.showGrid(x=True, y=True, alpha=0.25)
        self.clean_plot.setLabel("left", "Amplitude", units="mV")
        self.clean_plot.setLabel("bottom", "Time", units="s")
        self.clean_curve = self.clean_plot.plot(pen=pg.mkPen("#2ec4b6", width=1.8))
        grid.addWidget(self.clean_plot, 1, 0)

        # Col 1, Row 0: Heart Rate Readout
        hr_card = QtWidgets.QFrame()
        hr_card.setStyleSheet("background-color: #11161d; border: 1px solid #26303d; border-radius: 8px;")
        hr_layout = QtWidgets.QVBoxLayout(hr_card)
        hr_layout.setAlignment(QtCore.Qt.AlignCenter)

        hr_title = QtWidgets.QLabel("HEART RATE")
        hr_title.setAlignment(QtCore.Qt.AlignCenter)
        hr_title.setStyleSheet("color: #8d99ae; font-size: 14px; font-weight: bold; border: none;")

        self.hr_label = QtWidgets.QLabel("0.00")
        self.hr_label.setAlignment(QtCore.Qt.AlignCenter)
        self.hr_label.setStyleSheet("color: #ffd166; font-size: 48px; font-weight: bold; border: none;")

        hr_unit = QtWidgets.QLabel("BPM")
        hr_unit.setAlignment(QtCore.Qt.AlignCenter)
        hr_unit.setStyleSheet("color: #8d99ae; font-size: 16px; border: none;")

        hr_layout.addWidget(hr_title)
        hr_layout.addWidget(self.hr_label)
        hr_layout.addWidget(hr_unit)
        grid.addWidget(hr_card, 0, 1)

        # Col 1, Row 1: Real-Time Metrics
        metrics_card = QtWidgets.QFrame()
        metrics_card.setStyleSheet("background-color: #11161d; border: 1px solid #26303d; border-radius: 8px;")
        metrics_layout = QtWidgets.QVBoxLayout(metrics_card)
        metrics_layout.setAlignment(QtCore.Qt.AlignCenter)
        metrics_layout.setSpacing(10)

        metrics_title = QtWidgets.QLabel("REAL-TIME METRICS")
        metrics_title.setAlignment(QtCore.Qt.AlignCenter)
        metrics_title.setStyleSheet("color: #8d99ae; font-size: 14px; font-weight: bold; border: none;")
        metrics_layout.addWidget(metrics_title)

        self.dropped_label = QtWidgets.QLabel("Dropped Samples: 0")
        self.dropped_label.setAlignment(QtCore.Qt.AlignCenter)
        self.dropped_label.setStyleSheet("color: #2ec4b6; font-size: 15px; font-weight: bold; border: none;")
        metrics_layout.addWidget(self.dropped_label)

        self.max_rtt_label = QtWidgets.QLabel("Max RTT: 0.00 ms")
        self.max_rtt_label.setAlignment(QtCore.Qt.AlignCenter)
        self.max_rtt_label.setStyleSheet("color: #e0e6ed; font-size: 15px; border: none;")
        metrics_layout.addWidget(self.max_rtt_label)

        self.avg_rtt_label = QtWidgets.QLabel("Avg RTT: 0.00 ms")
        self.avg_rtt_label.setAlignment(QtCore.Qt.AlignCenter)
        self.avg_rtt_label.setStyleSheet("color: #e0e6ed; font-size: 15px; border: none;")
        metrics_layout.addWidget(self.avg_rtt_label)

        grid.addWidget(metrics_card, 1, 1)

        self.timer = QtCore.QTimer(self)
        self.timer.timeout.connect(self.update_ui)
        self.timer.start(33)

    def update_ui(self):
        nt, ny, ct, cy, hr, dropped, max_rtt, avg_rtt = self.state.get_snapshot()
        win = self.state.history_seconds

        if nt.size > 0:
            self.noisy_curve.setData(nt, ny)
            self.noisy_plot.setXRange(max(0.0, nt[-1] - win), max(win, nt[-1]), padding=0.0)

        if ct.size > 0:
            self.clean_curve.setData(ct, cy)
            self.clean_plot.setXRange(max(0.0, ct[-1] - win), max(win, ct[-1]), padding=0.0)

        self.hr_label.setText(f"{hr:.2f}")

        drop_color = "#ff6b6b" if dropped > 0 else "#2ec4b6"
        self.dropped_label.setStyleSheet(f"color: {drop_color}; font-size: 15px; font-weight: bold; border: none;")
        self.dropped_label.setText(f"Dropped Samples: {dropped}")
        self.max_rtt_label.setText(f"Max RTT: {max_rtt:.2f} ms")
        self.avg_rtt_label.setText(f"Avg RTT: {avg_rtt:.2f} ms")

    def closeEvent(self, event: QtGui.QCloseEvent):
        self.stop_event.set()
        self.timer.stop()
        super().closeEvent(event)


if __name__ == "__main__":
    INPUT_FILE = r"C:\Users\willi\Desktop\ERTS_FINAL_PROJEKT\ECG_DATA\Session 2002\Data5_short.txt"
    PORT = "COM4"
    BAUD = 115200

    ser = serial.Serial(PORT, BAUD, timeout=0.1)
    ser.reset_input_buffer()
    ser.reset_output_buffer()

    state = SharedTelemetryState(fs_hz=250.0, history_seconds=10.0)
    stop_event = threading.Event()

    consumer = ConsumerThread(ser, state, stop_event)
    producer = ProducerThread(ser, state, stop_event, INPUT_FILE)

    consumer.start()
    producer.start()

    app = QtWidgets.QApplication(sys.argv)
    window = EcgMonitorWindow(state, stop_event)
    window.show()
    exit_code = app.exec_()

    stop_event.set()
    producer.join(timeout=1.0)
    consumer.join(timeout=1.0)
    ser.close()
    sys.exit(exit_code)