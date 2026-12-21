#ifndef BLOCK_SORT_H
#define BLOCK_SORT_H

#include <stdbool.h>
#include "mesh.h"

// Returns true iff B = k^4 for some integer k >= 1 (so B^(1/4) and B^(3/4) are exact integers)
bool block_size_is_valid(int B);

// Sorts all q^2 blocks of size B x B (B = M / q) in parallel into column-major order
// using Leighton's Subsection 1.6.3 algorithm + local odd-column reversal.
// Returns the number of parallel mesh steps executed by Phase 1.
int phase1_block_sort(Node **grid, int M, int q);

#endif