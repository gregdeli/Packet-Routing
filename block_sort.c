#include "block_sort.h"
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>

// Exact integer ceil(log2(x)) for x >= 1
static int ceil_log2_int(int x) {
    int p = 0;
    int v = 1;
    while (v < x) {
        v <<= 1;
        p++;
    }
    return p;
}

// Strict weak ordering: a < b
// Empty packets sort after all valid packets.
// Ties in dest_c are broken by dest_r (also ensures Phase 2 per-edge queues stay <= 2q - 1).
static inline bool pkt_less(Packet a, Packet b) {
    if (!a.valid) return false;
    if (!b.valid) return true;
    if (a.dest_c != b.dest_c) return a.dest_c < b.dest_c;
    return a.dest_r < b.dest_r;
}

// Nearest-neighbor comparison-exchange on a mesh edge
static inline void compare_exchange(Packet *a, Packet *b, bool ascending) {
    bool swap = ascending ? pkt_less(*b, *a) : pkt_less(*a, *b);
    if (swap) {
        Packet tmp = *a;
        *a = *b;
        *b = tmp;
    }
}

// Odd-even transposition sort on a single column segment of length H starting at (r0, col).
// Takes H parallel mesh steps (0 if H <= 1).
static int odd_even_sort_col(Node **grid, int r0, int col, int H, bool ascending) {
    if (H <= 1) return 0;
    for (int step = 0; step < H; step++) {
        int start = step % 2;
        for (int i = start; i + 1 < H; i += 2) {
            compare_exchange(&grid[r0 + i][col].pkt,
                             &grid[r0 + i + 1][col].pkt,
                             ascending);
        }
    }
    return H;
}

// Odd-even transposition sort on a single row segment of length W starting at (row, c0), left-to-right.
// Takes W parallel mesh steps (0 if W <= 1).
static int odd_even_sort_row(Node **grid, int row, int c0, int W) {
    if (W <= 1) return 0;
    for (int step = 0; step < W; step++) {
        int start = step % 2;
        for (int j = start; j + 1 < W; j += 2) {
            compare_exchange(&grid[row][c0 + j].pkt,
                             &grid[row][c0 + j + 1].pkt,
                             true);
        }
    }
    return W;
}

// Local 1D greedy routing to reverse a column of length B starting at (r0, col).
// Moves the packet initially at local row r to local row (B - 1 - r) using nearest-neighbor hops.
// By Leighton 1.7.1, a 1D one-to-one permutation has zero edge contention and takes B - 1 steps.
typedef struct {
    Packet pkt;
    int dest;
    bool active;
} LinearSlot;

static int reverse_col_local_greedy(Node **grid, int r0, int col, int B) {
    if (B <= 1) return 0;

    LinearSlot *down = (LinearSlot *)malloc((size_t)B * sizeof(LinearSlot));
    LinearSlot *up = (LinearSlot *)malloc((size_t)B * sizeof(LinearSlot));
    LinearSlot *next_down = (LinearSlot *)malloc((size_t)B * sizeof(LinearSlot));
    LinearSlot *next_up = (LinearSlot *)malloc((size_t)B * sizeof(LinearSlot));
    Packet *done = (Packet *)malloc((size_t)B * sizeof(Packet));
    if (!down || !up || !next_down || !next_up || !done) {
        fprintf(stderr, "Error: failed to allocate column reversal buffers\n");
        exit(EXIT_FAILURE);
    }

    int active_count = 0;
    for (int r = 0; r < B; r++) {
        down[r].active = false;
        up[r].active = false;
        int target = B - 1 - r;
        Packet p = grid[r0 + r][col].pkt;
        if (target == r) {
            done[r] = p;
        } else if (target > r) {
            down[r] = (LinearSlot){p, target, true};
            active_count++;
        } else {
            up[r] = (LinearSlot){p, target, true};
            active_count++;
        }
    }

    int steps = 0;
    while (active_count > 0) {
        steps++;
        for (int r = 0; r < B; r++) {
            next_down[r].active = false;
            next_up[r].active = false;
        }
        active_count = 0;

        for (int r = 0; r < B; r++) {
            if (down[r].active) {
                int nr = r + 1;
                if (down[r].dest == nr) {
                    done[nr] = down[r].pkt;
                } else {
                    next_down[nr] = down[r];
                    active_count++;
                }
            }
            if (up[r].active) {
                int nr = r - 1;
                if (up[r].dest == nr) {
                    done[nr] = up[r].pkt;
                } else {
                    next_up[nr] = up[r];
                    active_count++;
                }
            }
        }

        LinearSlot *tmp = down; down = next_down; next_down = tmp;
        tmp = up; up = next_up; next_up = tmp;
    }

    for (int r = 0; r < B; r++) {
        grid[r0 + r][col].pkt = done[r];
    }

    free(down);
    free(up);
    free(next_down);
    free(next_up);
    free(done);
    return steps;
}

// Sort a single B x B block starting at (r0, c0) into column-major order:
//   1. Transposed Shearsort into column-snakelike order: B * (2 * ceil(log2(B)) + 1) steps
//      (even local columns sorted top->bottom, odd local columns sorted bottom->top).
//   2. Reverse odd-indexed local columns via local 1D greedy routing: B - 1 steps
//      (produces column-major order so each row receives at most ceil(r_k / B) packets per column).
// Returns the number of parallel mesh steps for this block.
static int sort_block_shearsort_column_major(Node **grid, int r0, int c0, int B, bool parallel_inner) {
    if (B <= 1) return 0;

    int phases = ceil_log2_int(B) + 1;
    int total_steps = 0;

    // Step 1: Transposed Shearsort into column-snakelike order
    for (int p = 0; p < phases; p++) {
        int col_steps = 0;
        #pragma omp parallel for schedule(static) reduction(max:col_steps) if(parallel_inner)
        for (int c = 0; c < B; c++) {
            bool ascending = (c % 2 == 0);
            int s = odd_even_sort_col(grid, r0, c0 + c, B, ascending);
            if (s > col_steps) col_steps = s;
        }
        total_steps += col_steps;

        if (p < phases - 1) {
            int row_steps = 0;
            #pragma omp parallel for schedule(static) reduction(max:row_steps) if(parallel_inner)
            for (int r = 0; r < B; r++) {
                int s = odd_even_sort_row(grid, r0 + r, c0, B);
                if (s > row_steps) row_steps = s;
            }
            total_steps += row_steps;
        }
    }

    // Step 2: Reverse odd-indexed local columns to convert column-snakelike into column-major order
    int rev_steps = 0;
    #pragma omp parallel for schedule(static) reduction(max:rev_steps) if(parallel_inner)
    for (int c = 1; c < B; c += 2) {
        int s = reverse_col_local_greedy(grid, r0, c0 + c, B);
        if (s > rev_steps) rev_steps = s;
    }
    total_steps += rev_steps;

    return total_steps;
}

int phase1_block_sort(Node **grid, int M, int q) {
    if (q < 1 || q > M || M % q != 0) {
        fprintf(stderr, "Error: require 1 <= q <= M and M divisible by q (got M=%d, q=%d)\n", M, q);
        exit(EXIT_FAILURE);
    }

    int B = M / q; // B = √N / q
    if (B <= 1) return 0;

    int max_steps = 0;
    bool parallel_blocks = (q > 1);
    bool parallel_inner = (q == 1);

    #pragma omp parallel for collapse(2) schedule(static) reduction(max:max_steps) if(parallel_blocks)
    for (int br = 0; br < q; br++) {
        for (int bc = 0; bc < q; bc++) {
            int block_steps = sort_block_shearsort_column_major(grid, br * B, bc * B, B, parallel_inner);
            if (block_steps > max_steps) {
                max_steps = block_steps;
            }
        }
    }

    return max_steps;
}
