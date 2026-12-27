#ifndef BLOCK_SORT_H
#define BLOCK_SORT_H

#include "mesh.h"

// Phase 1: sort all q^2 blocks (B x B, B = M / q) into column-major order
// Returns the number of parallel mesh steps
int phase1_block_sort(Node **grid, int M, int q);

#endif