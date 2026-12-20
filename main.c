#include <stdio.h>
#include <assert.h>
#include "mesh.h"
#include "block_sort.h"

static bool is_block_column_major_sorted(Node **grid, int r0, int c0, int B) {
    Packet prev = empty_packet();
    bool has_prev = false;

    for (int c = 0; c < B; c++) {
        for (int r = 0; r < B; r++) {
            Packet cur = grid[r0 + r][c0 + c].pkt;
            if (has_prev) {
                if (prev.valid && cur.valid) {
                    if (prev.dest_c > cur.dest_c) return false;
                    if (prev.dest_c == cur.dest_c && prev.dest_r > cur.dest_r) return false;
                } else if (!prev.valid && cur.valid) {
                    // Valid packets should come before empty slots
                    return false;
                }
            }
            prev = cur;
            has_prev = true;
        }
    }
    return true;
}

int main(void) {
    int M = 4;
    int q = 2;
    int B = M / q;

    // 1-indexed (dest_r, dest_c) test grid matching the input
    int init_r[4][4] = {
        {1, 2, 3, 4},
        {1, 2, 1, 2},
        {3, 4, 3, 4},
        {1, 2, 3, 4}
    };
    int init_c[4][4] = {
        {4, 4, 4, 4},
        {1, 1, 2, 2},
        {1, 1, 2, 2},
        {3, 3, 3, 3}
    };

    Node **grid = mesh_create(M, q);

    int id = 0;
    for (int r = 0; r < M; r++) {
        for (int c = 0; c < M; c++) {
            grid[r][c].pkt = (Packet){id++, init_r[r][c], init_c[r][c], true};
        }
    }

    printf("Initial 4x4 grid (dest_r, dest_c):\n");
    mesh_print_phase1(grid, M);

    phase1_block_sort(grid, M, q);

    printf("\nAfter Phase 1 block sort (q = %d, block size = %dx%d):\n", q, B, B);
    mesh_print_phase1(grid, M);

    // Verify each B x B block is sorted in column-major order
    for (int br = 0; br < q; br++) {
        for (int bc = 0; bc < q; bc++) {
            assert(is_block_column_major_sorted(grid, br * B, bc * B, B));
        }
    }
    printf("\nAll %d blocks verified in column-major order!\n", q * q);

    mesh_free(grid, M);
    return 0;
}
