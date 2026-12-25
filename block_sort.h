#ifndef BLOCK_SORT_H
#define BLOCK_SORT_H

#include <stdbool.h>
#include "mesh.h"

// Sorts all q^2 blocks of size B x B (B = M / q) in parallel into column-major order
// using Shearsort (column-snakelike order) followed by local odd-column reversal.
// Requires 1 <= q <= M and M divisible by q.
// Returns the number of parallel mesh steps executed by Phase 1.
int phase1_block_sort(Node **grid, int M, int q);

#endif