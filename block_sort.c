#include "block_sort.h"
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>

// Exact integer floor/exact fourth root: returns k if B == k^4, else -1
static int exact_fourth_root(int B) {
    if (B <= 0) return -1;
    int k = 1;
    while (1) {
        long long k2 = (long long)k * k;
        long long k4 = k2 * k2;
        if (k4 == B) return k;
        if (k4 > B) return -1;
        k++;
    }
}

bool block_size_is_valid(int B) {
    return exact_fourth_root(B) > 0;
}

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

// Rectangular transposed Shearsort on an H x W submesh into column-snakelike order
// (even local cols ascending top->bottom, odd local cols descending bottom->top).
// Returns the number of parallel mesh steps (all columns / all rows advance in lockstep).
static int shearsort_rect_col_snake(Node **grid, int r0, int c0, int H, int W) {
    if (H <= 1 && W <= 1) return 0;
    int phases = (W <= 1) ? 1 : ceil_log2_int(W) + 1;
    int steps = 0;

    for (int p = 0; p < phases; p++) {
        int col_steps = 0;
        for (int c = 0; c < W; c++) {
            bool ascending = (c % 2 == 0);
            col_steps = odd_even_sort_col(grid, r0, c0 + c, H, ascending);
        }
        steps += col_steps;

        if (p < phases - 1) {
            int row_steps = 0;
            for (int r = 0; r < H; r++) {
                row_steps = odd_even_sort_row(grid, r0 + r, c0, W);
            }
            steps += row_steps;
        }
    }

    return steps;
}

// Local 1D greedy routing permutation along a column of length B starting at (r0, col).
// Moves the packet initially at local row r to local row dest_row[r] using nearest-neighbor hops.
// By Leighton 1.7.1, a 1D one-to-one permutation has zero edge contention and takes max |dest - r| steps (<= B - 1).
typedef struct {
    Packet pkt;
    int dest;
    bool active;
} LinearSlot;

static int permute_col_local_greedy(Node **grid, int r0, int col, int B, const int *dest_row,
                                    LinearSlot *down, LinearSlot *up,
                                    LinearSlot *next_down, LinearSlot *next_up,
                                    Packet *done) {
    int active_count = 0;
    for (int r = 0; r < B; r++) {
        down[r].active = false;
        up[r].active = false;
        int target = dest_row[r];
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
    return steps;
}

// Helper to locate snake position idx (0 .. B*B - 1) in column-snakelike order of a B x B block
static inline Packet *col_snake_cell(Node **grid, int r0, int c0, int B, int idx) {
    int c = idx / B;
    int off = idx % B;
    int r = (c % 2 == 0) ? off : (B - 1 - off);
    return &grid[r0 + r][c0 + c].pkt;
}

// Sort a single B x B block starting at (r0, c0) into column-major order using
// Leighton's Subsection 1.6.3 3B + o(B) column-snakelike sort + (B - 1)-step local odd-column reversal.
// Requires B = k^4 (k >= 1). Returns the number of parallel mesh steps for this block.
static int sort_block_1_6_3_column_major(Node **grid, int r0, int c0, int B, int k) {
    if (B <= 1) return 0;

    int s = k * k * k; // s = B^(3/4), k = B^(1/4), B = k * s
    int total_steps = 0;

    // Reusable per-block scratch buffers for 1D local greedy routing (Steps 2 and 9)
    int *unshuffle_dest = (int *)malloc((size_t)B * sizeof(int));
    int *reverse_dest = (int *)malloc((size_t)B * sizeof(int));
    LinearSlot *buf_a = (LinearSlot *)malloc((size_t)B * sizeof(LinearSlot));
    LinearSlot *buf_b = (LinearSlot *)malloc((size_t)B * sizeof(LinearSlot));
    LinearSlot *buf_c = (LinearSlot *)malloc((size_t)B * sizeof(LinearSlot));
    LinearSlot *buf_d = (LinearSlot *)malloc((size_t)B * sizeof(LinearSlot));
    Packet *done_buf = (Packet *)malloc((size_t)B * sizeof(Packet));
    if (!unshuffle_dest || !reverse_dest || !buf_a || !buf_b || !buf_c || !buf_d || !done_buf) {
        fprintf(stderr, "Error: failed to allocate block sort scratch buffers\n");
        exit(EXIT_FAILURE);
    }

    for (int r = 0; r < B; r++) {
        unshuffle_dest[r] = (r % k) * s + (r / k);
        reverse_dest[r] = B - 1 - r;
    }

    // Step 1: Sort each s x s sub-block into column-snakelike order via Shearsort (all k^2 in parallel)
    int step1_steps = 0;
    for (int sr = 0; sr < k; sr++) {
        for (int sc = 0; sc < k; sc++) {
            step1_steps = shearsort_rect_col_snake(grid, r0 + sr * s, c0 + sc * s, s, s);
        }
    }
    total_steps += step1_steps;

    // Step 2: k-way unshuffle along each column via local 1D greedy routing (all B columns in parallel)
    int step2_steps = 0;
    for (int c = 0; c < B; c++) {
        step2_steps = permute_col_local_greedy(grid, r0, c0 + c, B, unshuffle_dest,
                                               buf_a, buf_b, buf_c, buf_d, done_buf);
    }
    total_steps += step2_steps;

    // Step 3: Sort each s x s sub-block into column-snakelike order via Shearsort (all k^2 in parallel)
    int step3_steps = 0;
    for (int sr = 0; sr < k; sr++) {
        for (int sc = 0; sc < k; sc++) {
            step3_steps = shearsort_rect_col_snake(grid, r0 + sr * s, c0 + sc * s, s, s);
        }
    }
    total_steps += step3_steps;

    // Step 4: Sort each full block row in linear order left-to-right (all B rows in parallel)
    int step4_steps = 0;
    for (int r = 0; r < B; r++) {
        step4_steps = odd_even_sort_row(grid, r0 + r, c0, B);
    }
    total_steps += step4_steps;

    // Step 5: Collectively sort sub-block pairs (0,1), (2,3), ... of each horizontal slice, column-snakelike
    int step5_steps = 0;
    for (int sr = 0; sr < k; sr++) {
        for (int sc = 0; sc + 1 < k; sc += 2) {
            step5_steps = shearsort_rect_col_snake(grid, r0 + sr * s, c0 + sc * s, s, 2 * s);
        }
    }
    total_steps += step5_steps;

    // Step 6: Collectively sort sub-block pairs (1,2), (3,4), ... of each horizontal slice, column-snakelike
    int step6_steps = 0;
    for (int sr = 0; sr < k; sr++) {
        for (int sc = 1; sc + 1 < k; sc += 2) {
            step6_steps = shearsort_rect_col_snake(grid, r0 + sr * s, c0 + sc * s, s, 2 * s);
        }
    }
    total_steps += step6_steps;

    // Step 7: Sort each full block column linearly according to the overall block snake (even ↓, odd ↑)
    int step7_steps = 0;
    for (int c = 0; c < B; c++) {
        bool ascending = (c % 2 == 0);
        step7_steps = odd_even_sort_col(grid, r0, c0 + c, B, ascending);
    }
    total_steps += step7_steps;

    // Step 8: 2 * B^(3/4) steps of odd-even transposition sort along the block's column-snake
    int snake_len = B * B;
    int snake_steps = 2 * s;
    for (int step = 0; step < snake_steps; step++) {
        int start = step % 2;
        for (int idx = start; idx + 1 < snake_len; idx += 2) {
            Packet *a = col_snake_cell(grid, r0, c0, B, idx);
            Packet *b = col_snake_cell(grid, r0, c0, B, idx + 1);
            compare_exchange(a, b, true);
        }
    }
    total_steps += snake_steps;

    // Step 9 (1.7.4): Reverse odd-indexed columns via local 1D greedy routing to produce column-major order
    int step9_steps = 0;
    for (int c = 1; c < B; c += 2) {
        step9_steps = permute_col_local_greedy(grid, r0, c0 + c, B, reverse_dest,
                                               buf_a, buf_b, buf_c, buf_d, done_buf);
    }
    total_steps += step9_steps;

    free(unshuffle_dest);
    free(reverse_dest);
    free(buf_a);
    free(buf_b);
    free(buf_c);
    free(buf_d);
    free(done_buf);

    return total_steps;
}

int phase1_block_sort(Node **grid, int M, int q) {
    int B = M / q; // B = √N / q
    int k = exact_fourth_root(B);
    if (k <= 0) {
        fprintf(stderr, "Error: block size B = M/q = %d must be a 4th power k^4 (e.g., 1, 16, 81, 256)\n", B);
        exit(EXIT_FAILURE);
    }

    int max_steps = 0;

    #pragma omp parallel for collapse(2) schedule(static) reduction(max:max_steps)
    for (int br = 0; br < q; br++) {
        for (int bc = 0; bc < q; bc++) {
            int block_steps = sort_block_1_6_3_column_major(grid, br * B, bc * B, B, k);
            if (block_steps > max_steps) {
                max_steps = block_steps;
            }
        }
    }

    return max_steps;
}