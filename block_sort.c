#include "block_sort.h"
#include <math.h>
#include <omp.h>

// a < b
static inline bool pkt_less(Packet a, Packet b){
    if (!a.valid) return false; // if a is empty
    if (!b.valid) return true; // if b is empty
    if (a.dest_c != b.dest_c) return a.dest_c < b.dest_c; // packets ordered by dest column
    return a.dest_r < b.dest_r; // if they share the same dest column order by dest row
}


// Basic comparison-exchange operation on a mesh edge
static inline void compare_exchange(Packet *a, Packet *b, bool ascending) {
    // when ascending we want a<=b, otherwise b<=a
    bool swap = ascending ? pkt_less(*b, *a) : pkt_less(*a, *b);
    if (swap) {
        Packet tmp = *a;
        *a = *b;
        *b = tmp;
    }
}

// Odd - Even transposition sort on a single column in a B x B block
static void sort_block_col(Node **grid, int r0, int col, int B, bool ascending) {
    for (int step = 0; step < B; step++) {
        int start = step % 2;
        for (int i = start; i + 1 < B; i += 2) {
            compare_exchange(&grid[r0 + i][col].pkt,
                             &grid[r0 + i + 1][col].pkt,
                             ascending);
        }
    }
}

// Odd - Even transposition sort on a single row in a B x B block
static void sort_block_row(Node **grid, int row, int c0, int B) {
    for (int step = 0; step < B; step++) {
        int start = step % 2;
        for (int j = start; j + 1 < B; j += 2) {
            compare_exchange(&grid[row][c0 + j].pkt,
                             &grid[row][c0 + j + 1].pkt,
                             true);
        }
    }
}

// Sort a single B x B block starting at (r0,c0) into column-major order
void sort_block_column_major(Node **grid, int r0, int c0, int B){
    int phases = (B <= 1) ? 0 : (int)ceil(log2((double)B)) + 1;

    // Column-Snakelike Sort
    for(int p = 0; p < phases; p++){
        // Sort columns: even cols ascending (top->bottom), odd cols descending
        for (int c = 0; c < B; c++) {
            bool ascending = (c % 2 == 0);
            sort_block_col(grid, r0, c0 + c, B, ascending);
        }

        // Sort rows left-to-right (skip on final phase)
        if (p < phases - 1) {
            for (int r = 0; r < B; r++) {
                sort_block_row(grid, r0 + r, c0, B);
            }
        }
    }

    // Reverse odd-indexed columns to get column-major order
    for (int c = 1; c < B; c += 2) {
        for (int i = 0; i < B / 2; i++) {
            // swap symmetric rows
            Packet tmp = grid[r0 + i][c0 + c].pkt;
            grid[r0 + i][c0 + c].pkt = grid[r0 + B - 1 - i][c0 + c].pkt;
            grid[r0 + B - 1 - i][c0 + c].pkt = tmp;
        }
    }
} 

void phase1_block_sort(Node **grid, int M, int q){
    int B = M / q; // B = √N/q

    #pragma omp parallel for collapse(2) schedule(static)
    for (int br = 0; br < q; br++){
        for (int bc = 0; bc < q; bc++){
            sort_block_column_major(grid, br * B, bc * B, B);
        }
    }
}