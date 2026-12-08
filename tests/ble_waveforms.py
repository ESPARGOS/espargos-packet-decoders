"""Independent deterministic GFSK fixtures for decoder consumers."""

import numpy as np


def waveform(address, *, phy=0, divider=8, cfo=30_000, noise=0.02, corrupt=False, length=8):
    rate = 2_000_000 if phy else 1_000_000
    fs = 32_000_000 // divider
    sps = fs // rate
    advertising = address == 0x8E89BED6
    pdu = bytes([0x42 if advertising else 1, length]) + bytes(range(length))
    crc = 0xAAAAAA
    for byte in pdu:
        for bit in range(8):
            crc = (crc >> 1) ^ (0xDA6000 if (crc ^ (byte >> bit)) & 1 else 0)
    if corrupt:
        crc ^= 1
    data = pdu + crc.to_bytes(3, "little")
    bits = np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little")
    whitening = 37 | 64
    whitened = []
    for bit in bits:
        whitened.append(int(bit) ^ (whitening & 1))
        whitening = (whitening >> 1) ^ (0x44 if whitening & 1 else 0)
    preamble = np.tile([address & 1, 1 - (address & 1)], 8 if phy else 4)
    bits = np.r_[preamble, np.unpackbits(np.frombuffer(address.to_bytes(4, "little"), np.uint8), bitorder="little"), whitened]
    t = np.arange(-sps, sps + 1)
    h = np.exp(-t * t / (2 * (0.2625 * sps) ** 2))
    deviation = np.convolve(np.repeat(bits * 2.0 - 1, sps), h / h.sum(), mode="same")
    phase = -np.cumsum(deviation * 2 * np.pi * rate * 0.25 / fs)
    signal = np.exp(1j * (phase + 2 * np.pi * (2_000_000 + cfo) / fs * np.arange(len(phase))))
    signal = np.r_[np.zeros(40 * sps), signal, np.zeros(16 * fs // 1_000_000)]
    rng = np.random.default_rng(42)
    signal += noise * (rng.normal(size=len(signal)) + 1j * rng.normal(size=len(signal)))
    return signal * 150, pdu


def coded_waveform(*, coding=8, divider=8, channel=37, cfo=30000, noise=0.02, corrupt=False, length=12, header_bits=None):
    """Independent BLE convolutional encoder, symbol mapper and GFSK transmitter."""
    address = 0x8E89BED6
    # ADV_EXT_IND with AdvA in its extended header.
    pdu = bytes([7, 8 + length, 7, 1]) + bytes.fromhex("70e5e5a0ed30") + bytes(range(length))
    crc = 0xAAAAAA
    for byte in pdu:
        for k in range(8):
            crc = (crc >> 1) ^ (0xDA6000 if (crc ^ (byte >> k)) & 1 else 0)
    if corrupt:
        crc ^= 1
    bits = np.unpackbits(np.frombuffer(pdu + crc.to_bytes(3, "little"), np.uint8), bitorder="little")
    whitening = channel | 64
    whitened = []
    for bit in bits:
        whitened.append(int(bit) ^ (whitening & 1))
        whitening = (whitening >> 1) ^ (0x44 if whitening & 1 else 0)

    def encode(data, spreading):
        # Shift register ordered newest to oldest, independent from decoder trellis.
        register = [0, 0, 0]
        output = []
        for bit in data:
            a = int(bit) ^ register[0] ^ register[1] ^ register[2]
            b = int(bit) ^ register[1] ^ register[2]
            register = [int(bit), *register[:2]]
            for value in (a, b):
                output.extend(([1, 1, 0, 0] if value else [0, 0, 1, 1]) if spreading == 8 else [value])
        return output

    first = list(np.unpackbits(np.frombuffer(address.to_bytes(4, "little"), np.uint8), bitorder="little")) + [int(coding == 2), 0, 0, 0, 0]
    header = encode(first, 8) if header_bits is None else [x for bit in header_bits for x in ([1, 1, 0, 0] if bit else [0, 0, 1, 1])]
    symbols = np.r_[np.tile([0, 0, 1, 1, 1, 1, 0, 0], 10), header, encode(whitened + [0, 0, 0], coding)]
    fs = 32000000 // divider
    sps = fs // 1000000
    t = np.arange(-sps, sps + 1)
    h = np.exp(-t * t / (2 * (0.2625 * sps) ** 2))
    deviation = np.convolve(np.repeat(symbols * 2.0 - 1, sps), h / h.sum(), mode="same")
    phase = -np.cumsum(deviation * 2 * np.pi * 250000 / fs)
    signal = np.exp(1j * (phase + 2 * np.pi * (2000000 + cfo) / fs * np.arange(len(phase))))
    signal = np.r_[np.zeros(40 * sps), signal, np.zeros(16 * sps)]
    rng = np.random.default_rng(42)
    signal += noise * (rng.normal(size=len(signal)) + 1j * rng.normal(size=len(signal)))
    return signal * 150, pdu
