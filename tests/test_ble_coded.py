"""LE Coded FEC regression against Bluetooth Core Vol 6 Part C section 2.2.

https://www.bluetooth.com/wp-content/uploads/Files/Specification/HTML/Core-54/out/en/low-energy-controller/sample-data.html
"""

import numpy as np
from espargos_packet_decoders import ble
from ble_waveforms import coded_waveform


def test_sig_access_address_and_termination():
    aa = "00110101 11010010 01111010 01011011 10010000 10111111 10001010 10001111"
    for coding, suffix in ((2, "0101001100"), (8, "1011110000")):
        for error in (None, 5, 22):
            header = [int(c) for c in aa.replace(" ", "") + suffix]
            if error is not None:
                header[error] ^= 1
            iq, pdu = coded_waveform(coding=coding, header_bits=header)
            raw = ((iq.real.astype(np.int32) & 1023) | ((iq.imag.astype(np.int32) & 1023) << 10)).astype(np.uint32)
            decoded = ble(raw, phy=2)
            assert decoded["coding"] == coding and decoded["crc_valid"]
            assert decoded["prefix"] == pdu


def test_coded_frame_must_fit_capture():
    z, _ = coded_waveform(coding=8, length=80)
    raw = ((z.real.astype(np.int32) & 1023) | ((z.imag.astype(np.int32) & 1023) << 10)).astype(np.uint32)
    assert len(raw) > 16384
    assert ble(raw[:16384]) is None
