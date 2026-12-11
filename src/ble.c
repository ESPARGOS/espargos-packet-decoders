// SPDX-License-Identifier: LGPL-3.0-or-later
/* Sensor-side admission for packet IQ. Energy only selects local candidates;
 * BLE preamble, access address, header, packet extent and modulation qualify
 * transmission. Advertising CRC is checked; unknown connection CRC seeds are
 * explicitly unverified. The host entry point also decodes the two LE Coded FEC blocks. */
#include "epd/ble.h"
#include <string.h>
#include <stdlib.h>

#define ADVERTISING_ACCESS_ADDRESS 0x8e89bed6u

static bool address_valid(uint32_t aa)
{
    if (aa == ADVERTISING_ACCESS_ADDRESS) return true;
    uint32_t difference = aa ^ ADVERTISING_ACCESS_ADDRESS;
    if (!(difference & (difference - 1))) return false;
    unsigned transitions = 0, last = aa & 1, run = 1, upper = 0;
    for (unsigned i = 1; i < 32; i++) {
        unsigned bit = (aa >> i) & 1;
        if (bit == last) { if (++run > 6) return false; }
        else { transitions++; if (i >= 27) upper++; run = 1; }
        last = bit;
    }
    return aa != (aa & 255u) * 0x01010101u && transitions <= 24 && upper >= 2;
}

/* AGC can settle partway through the preamble. The advertising access
 * address supplies 32 more known symbols from which to estimate the FSK
 * decision threshold. Only a matching advertising CRC can confirm this fit. */
static bool fit_advertising_address(const int16_t *symbols, int *center)
{
    int low_max = INT16_MIN, high_min = INT16_MAX;
    for (unsigned k = 0; k < 32; ++k) {
        const int value = symbols[k * 4];
        if ((ADVERTISING_ACCESS_ADDRESS >> k) & 1u) {
            if (value < high_min) high_min = value;
        } else {
            if (value > low_max) low_max = value;
        }
        if (low_max >= high_min) return false;
    }
    *center = (low_max + high_min) / 2;
    return abs(*center) <= 400;
}

static uint32_t advertising_crc(const uint8_t *pdu, unsigned bytes)
{
    uint32_t crc = 0xaaaaaa;
    for (unsigned i = 0; i < bytes; ++i)
        for (unsigned bit = 0; bit < 8; ++bit)
            crc = (crc >> 1) ^ (((crc ^ (pdu[i] >> bit)) & 1) ? 0xda6000 : 0);
    return crc;
}

/* Each FEC block starts in state zero. A survivor byte records the high
 * predecessor bit for all eight destination states at one trellis step. */
#define MAX_CODED_BITS ((2 + 255 + 3) * 8 + 3)
static int viterbi(const int16_t *samples, int center, unsigned coding,
                   unsigned count, bool terminated, uint8_t *bits)
{
    uint8_t survivors[MAX_CODED_BITS];
    int metrics[8] = {0};
    for (unsigned s = 1; s < 8; ++s) metrics[s] = -1000000000;
    for (unsigned n = 0; n < count; ++n) {
        int soft[2];
        for (unsigned k = 0; k < 2; ++k) {
            const int16_t *p = samples + 4 * n * coding + k * coding * 2;
            soft[k] = coding == 2 ? p[0] - center : p[0] + p[4] - p[8] - p[12];
        }
        int next[8];
        uint8_t high = 0;
        for (unsigned s = 0; s < 8; ++s) {
            unsigned prev = s >> 1, bit = s & 1;
            unsigned g1 = bit ^ (prev >> 1), g0 = g1 ^ (prev & 1);
            int branch = (g0 ? soft[0] : -soft[0]) + (g1 ? soft[1] : -soft[1]);
            int low_score = metrics[prev] + branch;
            int high_score = metrics[prev + 4] - branch;
            next[s] = low_score;
            if (high_score > low_score) {
                high |= 1u << s;
                next[s] = high_score;
            }
        }
        memcpy(metrics, next, sizeof(next));
        survivors[n] = high;
    }
    unsigned state = 0;
    if (!terminated)
        for (unsigned s = 1; s < 8; ++s)
            if (metrics[s] > metrics[state]) state = s;
    int score = metrics[state];
    while (count) {
        --count;
        bits[count] = state & 1;
        state = (state >> 1) | (((survivors[count] >> state) & 1u) << 2);
    }
    return score;
}

static void dewhiten(const uint8_t *bits, unsigned bytes, unsigned channel, uint8_t *pdu)
{
    unsigned whitening = channel | 64;
    for (unsigned i = 0; i < bytes; ++i) {
        unsigned value = 0;
        for (unsigned k = 0; k < 8; ++k) {
            value |= (*bits++ ^ (whitening & 1)) << k;
            whitening = (whitening >> 1) ^ ((whitening & 1) ? 0x44 : 0);
        }
        pdu[i] = value;
    }
}

/* samples points just past the coded preamble. There are four samples per
 * symbol. Decode enough of FEC block 2 to read the length before traceback
 * from the terminated end of the complete block. */
static bool decode_coded(const int16_t *samples, unsigned symbols, int center,
                         unsigned channel, epd_ble_packet_t *out, unsigned *coding_out)
{
    if (symbols < 37 * 8) return false;
    uint8_t bits[MAX_CODED_BITS], header[2], pdu[2 + 255 + 3];
    viterbi(samples, center, 8, 37, true, bits);
    uint32_t aa = 0;
    for (unsigned k = 0; k < 32; ++k) aa |= (uint32_t)bits[k] << k;
    if (bits[33] || !address_valid(aa)) return false;
    unsigned coding = bits[32] ? 2 : 8;
    samples += 4 * 37 * 8;
    symbols -= 37 * 8;
    if (symbols < 32 * coding) return false;
    viterbi(samples, center, coding, 32, false, bits);
    dewhiten(bits, 2, channel, header);
    bool advertising = aa == ADVERTISING_ACCESS_ADDRESS;
    if (advertising ? ((header[0] & 15) != 7 || (header[0] & 16))
                    : (!(header[0] & 3) || (header[0] & 0xe0))) return false;
    unsigned size = 2 + header[1], count = 8 * (size + 3) + 3;
    if (symbols < count * coding) return false;
    int score = viterbi(samples, center, coding, count, true, bits);
    dewhiten(bits, size + 3, channel, pdu);
    if (memcmp(header, pdu, 2)) return false;
    uint32_t crc = pdu[size] | (uint32_t)pdu[size + 1] << 8 | (uint32_t)pdu[size + 2] << 16;
    if (advertising) {
        if (advertising_crc(pdu, size) != crc) return false;
    } else if (symbols - count * coding > 64 || score < (int)(180 * count * coding)) {
        return false;
    }
    *out = (epd_ble_packet_t){.access_address = aa, .packet_crc = crc, .crc_valid = advertising,
        .identity_valid = true, .prefix_length = size < 32 ? size : 32};
    memcpy(out->prefix, pdu, out->prefix_length);
    *coding_out = coding;
    return true;
}

typedef bool (*coded_decoder)(const int16_t *, unsigned, int, unsigned, epd_ble_packet_t *, unsigned *);

/* Frequency discriminator with its filter state. A candidate is demodulated
 * only as far as the search reads: a burst without a preamble is rejected
 * after its first few hundred samples instead of after all of them, and a
 * packet costs its own length, not that of the capture around it. */
typedef struct {
    const uint32_t *iq;
    int16_t *work;
    unsigned capacity, at, step, target, taps, done, count, phase_step, shift;
    int hi[4], hq[4], previous[4];
    int si, sq, pi, pq, sum;
} demodulator_t;

static void demodulate_to(demodulator_t *d, unsigned end)
{
    if (end <= d->done) return;
    if (end > d->count) end = d->count;
    unsigned at = d->at;
    int si = d->si, sq = d->sq, pi = d->pi, pq = d->pq, sum = d->sum;
    for (unsigned n = d->done; n < end; n++) {
        uint32_t sample = d->iq[at];
        if (++at == d->capacity) at = 0;
        int i = (int)((sample & 1023) ^ 512) - 512;
        int q = (int)(((sample >> 10) & 1023) ^ 512) - 512;
        if (d->step > 1) {
            /* Mix the +2 MHz IF to baseband before averaging each decimation
             * interval. Output phases are multiples of a quarter turn, so
             * only the relative phases inside the interval need multiplies.
             * Q7 coefficients, indexed in sixteenths of a turn. */
            static const int16_t cos16[] = {128, 118, 91, 49, 0, -49, -91, -118};
            static const int16_t sin16[] = {0, 49, 91, 118, 128, 118, 91, 49};
            i *= 128;
            q *= 128;
            for (unsigned j = 1; j < d->step; ++j) {
                unsigned phase = j * d->phase_step;
                sample = d->iq[at];
                if (++at == d->capacity) at = 0;
                int x = (int)((sample & 1023) ^ 512) - 512;
                int y = (int)(((sample >> 10) & 1023) ^ 512) - 512;
                i += x * cos16[phase] + y * sin16[phase];
                q += y * cos16[phase] - x * sin16[phase];
            }
            i = (i + (int)d->step * 64) >> d->shift;
            q = (q + (int)d->step * 64) >> d->shift;
        }
        if (d->target == 4) { if (n & 1) { i = -i; q = -q; } }
        else {
            int a = i;
            switch (n & 3) {
            case 1: i = q; q = -a; break;
            case 2: i = -i; q = -q; break;
            case 3: i = -q; q = a; break;
            }
        }
        unsigned slot = n & (d->taps - 1);
        si += i - d->hi[slot]; sq += q - d->hq[slot]; d->hi[slot] = i; d->hq[slot] = q;
        int power = (si * si + sq * sq + pi * pi + pq * pq) / 2;
        int value = power ? ((pq * si - pi * sq) * 128 / power) * 8 : 0;
        pi = si; pq = sq;
        sum += value - d->previous[n & 3]; d->previous[n & 3] = value;
        d->work[n] = sum / 4;
    }
    d->at = at; d->si = si; d->sq = sq; d->pi = pi; d->pq = pq; d->sum = sum;
    if (end > d->done) d->done = end;
}

static bool demodulate(const uint32_t *iq, unsigned capacity, unsigned offset,
    unsigned words, unsigned rate, unsigned phy, unsigned channel,
    int16_t *work, size_t work_words, epd_ble_packet_t *out, coded_decoder decode, unsigned *coding)
{
    if (!iq || !work || !out || !capacity || offset >= capacity || words > capacity ||
        words < 128 || phy > (decode ? 2u : 1u) || channel > 39 ||
        (rate != 4000000 && rate != 8000000 && rate != 16000000 && rate != 32000000)) return false;
    unsigned target = phy == 1 ? 8 : 4, preamble = phy == 1 ? 16 : 8;
    unsigned step = rate / (target * 1000000u);
    if (!step) return false;
    unsigned count = words / step;
    if (count > work_words || count < (preamble + 72) * 4) return false;
    demodulator_t d = {.iq = iq, .work = work, .capacity = capacity, .at = offset, .step = step,
                       .target = target, .taps = target / 2, .count = count};
    d.phase_step = 32000000u / rate;
    d.shift = step == 8 ? 10 : step == 4 ? 9 : 8;
    if (phy != 1) {
        static const int pattern[8] = {-1,-1,1,1,1,1,-1,-1};
        for (unsigned start = 8; start < 256 && start + (376 + 43 * 2) * 4 < count; start++) {
            int sx = 0, xy = 0, xx = 0;
            demodulate_to(&d, start + 80 * 4);
            for (unsigned k = 0; k < 80; k++) {
                int x = work[start + k * 4];
                sx += x; xy += x * pattern[k & 7]; xx += x * x;
            }
            int center = sx / 80, amplitude = xy / 80;
            int variance = xx / 80 - center * center;
            if (abs(center) <= 400 && amplitude >= 80 && amplitude <= 600 && variance > 0 &&
                (int64_t)amplitude * amplitude * 100 >= (int64_t)variance * 85) {
                if (decode) {
                    demodulate_to(&d, count);
                    unsigned begin = start + 80 * 4;
                    if (decode(work + begin, (count - begin + 3) / 4, center, channel, out, coding)) return true;
                    continue;
                }
                /* Sensor admission stops at the coded preamble. */
                *out = (epd_ble_packet_t){0};
                return true;
            }
        }
    }
    if (phy == 2) return false;
    bool found = false;
    for (unsigned start = 8; start < 64 * target && start + (preamble + 72) * 4 < count; start++) {
        int sx = 0, xy = 0, xx = 0;
        demodulate_to(&d, start + (preamble + 32) * 4);
        for (unsigned k = 0; k < preamble; k++) {
            int x = work[start + k * 4];
            sx += x; xx += x * x; xy += k & 1 ? x : -x;
        }
        int center = sx / (int)preamble, amplitude = xy / (int)preamble;
        int variance = xx / (int)preamble - center * center;
        bool preamble_valid = abs(center) <= 400 && abs(amplitude) >= 80 &&
            abs(amplitude) <= 600 && variance > 0 &&
            (int64_t)amplitude * amplitude * 100 >= (int64_t)variance * 90;
        unsigned begin = start + preamble * 4;
        uint32_t aa = 0;
        if (preamble_valid) {
            for (unsigned bit = 0; bit < 32; bit++)
                if (work[begin + bit * 4] > center) aa |= 1u << bit;
            if ((aa & 1) != (unsigned)(amplitude < 0) || !address_valid(aa)) continue;
        } else {
            if (!fit_advertising_address(work + begin, &center)) continue;
            aa = ADVERTISING_ACCESS_ADDRESS;
        }
        uint8_t pdu[261];
        unsigned whitening = channel | 64, size = 2, bytes = 0;
        bool advertising = aa == ADVERTISING_ACCESS_ADDRESS;
        while (bytes < size + 3) {
            if (begin + (32 + (bytes + 1) * 8) * 4 >= count) break;
            demodulate_to(&d, begin + (32 + (bytes + 1) * 8) * 4);
            unsigned value = 0;
            for (unsigned bit = 0; bit < 8; bit++) {
                value |= ((work[begin + (32 + bytes * 8 + bit) * 4] > center) ^ (whitening & 1)) << bit;
                whitening = (whitening >> 1) ^ ((whitening & 1) ? 0x44 : 0);
            }
            pdu[bytes++] = value;
            if (bytes == 2) {
                size = value + 2 + (!advertising && !!(pdu[0] & 0x20));
                if (advertising) {
                    unsigned kind = pdu[0] & 15;
                    if (kind > 7 || (pdu[0] & 16) || (kind != 7 && (value < 6 || value > 37))) break;
                } else if (!(pdu[0] & 3) || (pdu[0] & 0xc0)) break;
            }
        }
        if (bytes != size + 3) continue;
        uint32_t received_crc = pdu[size] | (uint32_t)pdu[size + 1] << 8 | (uint32_t)pdu[size + 2] << 16;
        bool verified = advertising && advertising_crc(pdu, size) == received_crc;
        if (!verified) {
            if (!preamble_valid) continue;
            /* Retain identifiable BLE waveforms for cross-antenna recovery,
             * without labeling an unknown or failed CRC as valid. */
            unsigned n = 32 + (size + 3) * 8;
            if (count - (begin + n * 4) > 64 * target) continue;
            uint64_t error = 0;
            for (unsigned k = 0; k < n; k++) {
                int e = abs(work[begin + k * 4] - center) - 330;
                error += e * e;
            }
            if (error / n > 18000) continue;
        }
        if (!found || verified) {
            *out = (epd_ble_packet_t){.access_address = aa, .packet_crc = received_crc,
                .crc_valid = verified, .identity_valid = true, .prefix_length = size < 32 ? size : 32};
            memcpy(out->prefix, pdu, out->prefix_length);
            found = true;
        }
        if (verified) return true;
    }
    return found;
}

bool epd_ble_qualify(const uint32_t *iq, unsigned capacity, unsigned offset,
    unsigned words, unsigned rate, unsigned phy, unsigned channel,
    int16_t *work, size_t work_words, epd_ble_packet_t *out)
{
    return demodulate(iq, capacity, offset, words, rate, phy, channel, work, work_words, out, NULL, NULL);
}

bool epd_ble_decode(const uint32_t *iq, unsigned words, unsigned rate, unsigned phy, unsigned channel,
    int16_t *work, size_t work_words, epd_ble_packet_t *out, unsigned *coding)
{
    if (!coding || words > 16384) return false;
    *coding = 0;
    return demodulate(iq, words, 0, words, rate, phy, channel, work, work_words, out, decode_coded, coding);
}
