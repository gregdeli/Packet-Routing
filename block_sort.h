#ifndef BLOCK_SORT_H
#define BLOCK_SORT_H

#include "mesh.h"

// Sorts all q^2 blocks of size M/q x M/q in parallel into column-major order
void phase1_block_sort(Node **grid, int M, int q);

#endif