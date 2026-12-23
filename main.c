#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <math.h>
#include <time.h>
#include <omp.h>
#include "mesh.h"
#include "block_sort.h"
#include "routing.h"

// Populate an M x M grid with a random one-to-one permutation of destinations
static int populate_random_permutation(Node **grid, int M, unsigned int seed, bool *expected_dest) {
    int N = M * M;
    int *perm = (int *)malloc(N * sizeof(int));
    if (!perm) {
        fprintf(stderr, "Error: failed to allocate permutation array\n");
        exit(EXIT_FAILURE);
    }

    for (int i = 0; i < N; i++) {
        perm[i] = i;
    }

    // Fisher-Yates shuffle so every destination (dest_r, dest_c) is unique
    srand(seed);
    for (int i = N - 1; i > 0; i--) {
        int j = rand() % (i + 1);
        int tmp = perm[i];
        perm[i] = perm[j];
        perm[j] = tmp;
    }

    int idx = 0;
    for (int r = 0; r < M; r++) {
        for (int c = 0; c < M; c++) {
            int dest = perm[idx];
            grid[r][c].pkt = (Packet){
                .id = idx,
                .dest_r = dest / M,
                .dest_c = dest % M,
                .valid = true
            };
            expected_dest[dest] = true;
            idx++;
        }
    }

    free(perm);
    return N;
}

// Populate an M x M grid interactively from stdin (0-indexed dest_r dest_c, or -1 -1 for empty)
static int populate_manual(Node **grid, int M, bool *expected_dest) {
    int count = 0;
    printf("Enter destination 'dest_row dest_col' for each cell, 0-indexed [0..%d], or '-1 -1' for empty:\n", M - 1);

    for (int r = 0; r < M; r++) {
        for (int c = 0; c < M; c++) {
            int dr, dc;
            while (true) {
                printf("  Node (%d, %d): ", r, c);
                if (scanf("%d %d", &dr, &dc) != 2) {
                    fprintf(stderr, "\nError: invalid or incomplete input.\n");
                    exit(EXIT_FAILURE);
                }
                if (dr == -1 && dc == -1) {
                    grid[r][c].pkt = empty_packet();
                    break;
                }
                if (dr < 0 || dr >= M || dc < 0 || dc >= M) {
                    printf("  Out of bounds! Enter values in [0..%d] or '-1 -1'.\n", M - 1);
                    continue;
                }
                int flat = dr * M + dc;
                if (expected_dest[flat]) {
                    printf("  Duplicate destination (%d, %d)! Routing must be one-to-one.\n", dr, dc);
                    continue;
                }
                expected_dest[flat] = true;
                grid[r][c].pkt = (Packet){
                    .id = count++,
                    .dest_r = dr,
                    .dest_c = dc,
                    .valid = true
                };
                break;
            }
        }
    }
    return count;
}

// Verify that every expected destination (r, c) received its unique packet and no extras exist
static bool verify_delivery(Node **grid, int M, const bool *expected_dest, int total_packets) {
    bool *seen = (total_packets > 0) ? (bool *)calloc(total_packets, sizeof(bool)) : NULL;
    if (total_packets > 0 && !seen) {
        fprintf(stderr, "Error: failed to allocate verification array\n");
        exit(EXIT_FAILURE);
    }

    bool ok = true;
    int delivered_count = 0;
    for (int r = 0; r < M; r++) {
        for (int c = 0; c < M; c++) {
            Packet p = grid[r][c].delivered;
            bool expect = expected_dest[r * M + c];

            if (expect) {
                if (!p.valid || p.dest_r != r || p.dest_c != c ||
                    p.id < 0 || p.id >= total_packets || seen[p.id]) {
                    fprintf(stderr, "Verification failed at (%d, %d): valid=%d id=%d dest=(%d,%d)\n",
                            r, c, p.valid, p.id, p.dest_r, p.dest_c);
                    ok = false;
                } else {
                    seen[p.id] = true;
                    delivered_count++;
                }
            } else if (p.valid) {
                fprintf(stderr, "Unexpected packet at (%d, %d): id=%d dest=(%d,%d)\n",
                        r, c, p.id, p.dest_r, p.dest_c);
                ok = false;
            }
        }
    }

    if (delivered_count != total_packets) {
        fprintf(stderr, "Verification failed: delivered %d / %d packets\n", delivered_count, total_packets);
        ok = false;
    }

    free(seen);
    return ok;
}

// Compute theoretical Phase 1 bound: 4B + (10*ceil(3/4*log2(B)) + 11)*B^(3/4) - B^(1/4)
static int phase1_theoretical_bound(int B) {
    int b_1_4 = (int)llround(pow((double)B, 0.25));
    int b_3_4 = (int)llround(pow((double)B, 0.75));
    int ceil_3_4_logB = (int)ceil(0.75 * log2((double)B));
    return 4 * B + (10 * ceil_3_4_logB + 11) * b_3_4 - b_1_4;
}

int main(int argc, char *argv[]) {
    int M = 0;
    int q = 0;
    int mode = 1; // 1 = random permutation, 2 = manual input
    unsigned int seed = (unsigned int)time(NULL);

    if (argc == 1) {
        // Interactive stdin mode
        printf("=== Deterministic Parallel Packet Routing (Queue Size 2q - 1) ===\n");
        printf("Note: Block size B = M / q must be a 4th power k^4 (e.g., 1, 16, 81, 256)\n");
        printf("      so that B^(1/4) and B^(3/4) are exact integers for Leighton 1.6.3.\n\n");

        while (true) {
            printf("Enter grid dimension M (for M x M mesh): ");
            if (scanf("%d", &M) != 1) {
                fprintf(stderr, "Error: invalid input for M.\n");
                return EXIT_FAILURE;
            }
            if (M <= 0) {
                printf("  Invalid M: must be a positive integer. Please try again.\n");
                continue;
            }

            printf("Enter block partition parameter q (1 <= q <= %d, divides %d, with %d/q = k^4): ", M, M, M);
            if (scanf("%d", &q) != 1) {
                fprintf(stderr, "Error: invalid input for q.\n");
                return EXIT_FAILURE;
            }
            if (q < 1 || q > M || M % q != 0) {
                printf("  Invalid q: require 1 <= q <= M and M divisible by q (got M=%d, q=%d). Please try again.\n", M, q);
                continue;
            }
            if (!block_size_is_valid(M / q)) {
                printf("  Invalid block size B = M/q = %d: must be a 4th power k^4 (e.g., 1, 16, 81, 256). Please try again.\n", M / q);
                continue;
            }
            break;
        }

        printf("Select input mode:\n");
        printf("  1) Random one-to-one permutation\n");
        printf("  2) Manual packet destinations\n");
        printf("Choice [1/2]: ");
        if (scanf("%d", &mode) != 1 || (mode != 1 && mode != 2)) {
            fprintf(stderr, "Error: invalid choice (expected 1 or 2).\n");
            return EXIT_FAILURE;
        }

        if (mode == 1) {
            unsigned int user_seed = 0;
            printf("Enter random seed (0 for current time): ");
            if (scanf("%u", &user_seed) != 1) {
                fprintf(stderr, "Error: invalid seed.\n");
                return EXIT_FAILURE;
            }
            if (user_seed != 0) {
                seed = user_seed;
            }
        }
        printf("\n");
    } else if (argc >= 3 && argc <= 4) {
        // Non-interactive CLI mode: ./packet_routing M q [seed]
        M = atoi(argv[1]);
        q = atoi(argv[2]);
        if (argc == 4) {
            seed = (unsigned int)strtoul(argv[3], NULL, 10);
        }
        if (M <= 0 || q < 1 || q > M || M % q != 0 || !block_size_is_valid(M / q)) {
            fprintf(stderr,
                    "Error: require M > 0, 1 <= q <= M, M divisible by q, and B = M/q to be a 4th power k^4 (e.g., 1, 16, 81, 256).\n"
                    "       Got M=%d, q=%d (B=%d).\n",
                    M, q, (q > 0 && M % q == 0) ? (M / q) : -1);
            return EXIT_FAILURE;
        }
    } else {
        fprintf(stderr, "Usage:\n");
        fprintf(stderr, "  %s                (interactive stdin mode)\n", argv[0]);
        fprintf(stderr, "  %s M q [seed]     (CLI random permutation mode; B = M/q must be k^4)\n", argv[0]);
        return EXIT_FAILURE;
    }

    int B = M / q;
    int q_cap = 2 * q - 1;

    Node **grid = mesh_create(M, q);
    bool *expected_dest = (bool *)calloc((size_t)M * M, sizeof(bool));
    if (!expected_dest) {
        fprintf(stderr, "Error: failed to allocate destination tracking array\n");
        mesh_free(grid, M);
        return EXIT_FAILURE;
    }

    int total_packets = 0;
    if (mode == 1) {
        total_packets = populate_random_permutation(grid, M, seed, expected_dest);
    } else {
        total_packets = populate_manual(grid, M, expected_dest);
        printf("\n");
    }

    printf("=== Configuration ===\n");
    printf("Grid: %dx%d (N = %d) | Packets: %d | q = %d | Block size: %dx%d | Queue cap: %d\n",
           M, M, M * M, total_packets, q, B, B, q_cap);
    if (mode == 1) {
        printf("Mode: Random permutation (seed = %u) | OpenMP max threads: %d\n\n",
               seed, omp_get_max_threads());
    } else {
        printf("Mode: Manual input | OpenMP max threads: %d\n\n", omp_get_max_threads());
    }

    if (M <= 32) {
        printf("Initial grid (dest_r, dest_c):\n");
        mesh_print_phase1(grid, M);
        printf("\n");
    }

    // Phase 1: Parallel block sort into column-major order (Leighton 1.6.3 + local odd-col reversal)
    double t1_start = omp_get_wtime();
    int phase1_steps = phase1_block_sort(grid, M, q);
    double t1_end = omp_get_wtime();

    if (M <= 32) {
        printf("After Phase 1 (block column-major sort):\n");
        mesh_print_phase1(grid, M);
        printf("\n");
    }

    // Phase 2: Parallel synchronous greedy routing
    double t2_start = omp_get_wtime();
    RoutingStats stats = phase2_greedy_route(grid, M);
    double t2_end = omp_get_wtime();

    if (M <= 32) {
        printf("After Phase 2 (delivered packets):\n");
        mesh_print_delivered(grid, M);
        printf("\n");
    }

    bool ok = verify_delivery(grid, M, expected_dest, total_packets);

    printf("=== Results ===\n");
    printf("Phase 1 time:    %.6f s\n", t1_end - t1_start);
    printf("Phase 2 time:    %.6f s\n", t2_end - t2_start);
    printf("Phase 1 steps:   %d (theoretical bound: 4B + (10 3/4logB + 11)*B^3/4 - B^1/4 = 4B + o(B) = %d)\n",
           phase1_steps, phase1_theoretical_bound(B));
    printf("Phase 2 steps:   %d (theoretical bound: 2M - 2 = %d)\n", stats.steps, 2 * M - 2);
    printf("Total steps:     %d\n", phase1_steps + stats.steps);
    printf("Max queue size:  %d (per-edge capacity = %d)\n", stats.max_queue_size, q_cap);
    printf("Verification:    %s\n", ok ? "PASSED (all packets delivered correctly)" : "FAILED");

    free(expected_dest);
    mesh_free(grid, M);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
