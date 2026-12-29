#include <stddef.h>
#include <stdint.h>

static uint64_t torus_key(uint64_t current, const uint64_t table[7][256]) {
    uint64_t best = current;
    for (int j = 1; j < 14; ++j) {
        current = table[0][current & 255] ^ table[1][(current >> 8) & 255] ^
                  table[2][(current >> 16) & 255] ^ table[3][(current >> 24) & 255] ^
                  table[4][(current >> 32) & 255] ^ table[5][(current >> 40) & 255] ^
                  table[6][current >> 48];
        if (current < best) best = current;
    }
    return best;
}

/* The seven byte lookup tables describe one verified torus permutation. */
void orbit_keys(size_t size, const uint64_t *input, uint64_t *output,
                const uint64_t table[7][256]) {
    for (size_t i = 0; i < size; ++i) output[i] = torus_key(input[i], table);
}

/* Both input spans are strictly increasing. Return the length of their union. */
size_t merge_orbit_keys(size_t na, const uint64_t *a, size_t nb, const uint64_t *b,
                        uint64_t *out) {
    size_t i = 0, j = 0, k = 0;
    while (i < na && j < nb) {
        if (a[i] < b[j]) {
            out[k++] = a[i++];
        } else if (b[j] < a[i]) {
            out[k++] = b[j++];
        } else {
            out[k++] = a[i++];
            ++j;
        }
    }
    while (i < na) out[k++] = a[i++];
    while (j < nb) out[k++] = b[j++];
    return k;
}

/* Mark the new keys of the second ascending span, and merge the two spans. */
size_t merge_fresh_orbit_keys(size_t na, const uint64_t *a, size_t nb, const uint64_t *b,
                              uint64_t *out, uint8_t *fresh) {
    size_t i = 0, j = 0, k = 0;
    while (j < nb) {
        while (i < na && a[i] < b[j]) out[k++] = a[i++];
        fresh[j] = (i == na || a[i] != b[j]);
        if (!fresh[j]) ++i;
        out[k++] = b[j++];
    }
    while (i < na) out[k++] = a[i++];
    return k;
}

/* offsets initially delimit disjoint buckets with one slot per input index. */
void scatter_orbit_reference(size_t n, const uint16_t *keys, uint64_t *offsets,
                             uint32_t first, uint32_t *result) {
    for (size_t i = 0; i < n; ++i) result[offsets[keys[i]]++] = first + (uint32_t)i;
}

void order29_parity_masks(size_t n, const uint64_t *keys, const uint64_t *columns,
                          uint16_t *output) {
    for (size_t i = 0; i < n; ++i) {
        unsigned mask = 0;
        for (unsigned j = 0; j < 14; ++j)
            mask |= (unsigned)__builtin_parityll(keys[i] & columns[j]) << j;
        output[i] = (uint16_t)mask;
    }
}

/* The caller bounds every signed product and every partial sum by INT64_MAX. */
size_t verify_seven_codes(size_t size, const uint64_t *codes, const uint64_t *keys,
                          size_t na, size_t first, size_t last,
                          const int64_t gram_fives[][56], const int64_t rotated_sixes[][56],
                          const uint64_t *five_keys, const uint64_t *six_keys,
                          const uint64_t table[7][256]) {
    for (size_t i = 0; i < size; ++i) {
        const uint64_t code = codes[i];
        const size_t a = (size_t)(code >> 20);
        const size_t b = (size_t)((code >> 1) & 524287);
        if (a >= na || b < first || b >= last) return i;
        int64_t cross = 0;
        for (size_t j = 0; j < 56; ++j) cross += gram_fives[a][j] * rotated_sixes[b][j];
        if (cross != ((code & 1) ? 2 : -2)) return i;
        if (torus_key(five_keys[a] ^ six_keys[b], table) != keys[i]) return i;
    }
    return size;
}
