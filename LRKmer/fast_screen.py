import numpy as np
from numba import njit


@njit(cache=True, nogil=True)
def build_screens(known_d, marker_lookup):
    # Set a bit for the suffix of every exact encoded k-mer in each dictionary.
    known = np.zeros(1 << 21, dtype=np.uint8)
    marker = np.zeros(1 << 15, dtype=np.uint8)
    for code in known_d:
        v = code & ((1 << 24) - 1)
        known[v >> 3] |= np.uint8(1 << (v & 7))
    for code in marker_lookup:
        v = code & ((1 << 18) - 1)
        marker[v >> 3] |= np.uint8(1 << (v & 7))
    return known, marker


@njit(cache=True, nogil=True, fastmath=True)
def scan_windows_screened(bs, k, mask, b2i, known_d, specific_mask,
                          marker_lookup, marker_counts, known_bits, marker_bits):
    code = 0
    ok = 0
    hit = 0
    specific_hits = 0
    for i in range(bs.size):
        b = b2i[bs[i]]
        if b < 0:
            ok = 0
        else:
            code = ((code << 2) & mask) | b
            if ok < k:
                ok += 1
        if ok >= k:
            # Reject impossible marker matches; confirm all possible matches exactly.
            v = code & ((1 << 18) - 1)
            if marker_bits[v >> 3] & (1 << (v & 7)) and code in marker_lookup:
                marker_counts[marker_lookup[code]] += 1
            # Reject impossible classifier matches; confirm all possible matches exactly.
            v = code & ((1 << 24) - 1)
            if known_bits[v >> 3] & (1 << (v & 7)) and code in known_d:
                hit += 1
                if specific_mask[known_d[code]]:
                    specific_hits += 1
    return hit, specific_hits
