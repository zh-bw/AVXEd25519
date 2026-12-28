#include <inttypes.h>
#include <stdio.h>
#include "tedarith.h"

// Each input row holds three radix-2^29 coordinates and two radix-2^32 scalars.
static void pack(__m256i *dst, const uint32_t rows[4][43], int offset, int count)
{
    for (int i = 0; i < count; i++) {
        int j = offset + i;
        dst[i] = VSET64(rows[3][j], rows[2][j], rows[1][j], rows[0][j]);
    }
}

static void print_point(const ProPoint *q)
{
    const __m256i *coords[] = {q->x, q->y, q->z};
    for (int lane = 0; lane < 4; lane++) {
        for (int j = 0; j < 3; j++) {
            for (int i = 0; i < NWORDS; i++) {
                uint64_t limbs[4];
                _mm256_storeu_si256((__m256i *)limbs, coords[j][i]);
                printf("%" PRIu64 " ", limbs[lane]);
            }
        }
        putchar('\n');
    }
}

int main(void)
{
    uint32_t rows[4][43];
    ProPoint a, q;
    __m256i s[8], h[8];
    for (;;) {
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 43; j++) {
                if (scanf("%" SCNu32, &rows[i][j]) != 1)
                    return (i == 0 && j == 0 && feof(stdin)) ? 0 : 1;
            }
        }
        pack(a.x, rows, 0, NWORDS);
        pack(a.y, rows, 9, NWORDS);
        pack(a.z, rows, 18, NWORDS);
        pack(s, rows, 27, 8);
        pack(h, rows, 35, 8);
        ted_sep_double_scalar_mul(&q, &a, s, h);
        print_point(&q);
        ted_jsf_double_scalar_mul(&q, &a, s, h);
        print_point(&q);
        ted_naf_double_scalar_mul(&q, &a, s, h);
        print_point(&q);
    }
}
