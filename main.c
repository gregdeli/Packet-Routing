#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <time.h>
#include <omp.h>
#include "mesh.h"
#include "block_sort.h"
#include "routing.h"

// Fisher-Yates shuffle of an array of length n
static void shuffle_array(int *arr, int n) {
    for (int i = n - 1; i > 0; i--) {
        int j = rand() % (i + 1);
        int tmp = arr[i];
        arr[i] = arr[j];
        arr[j] = tmp;
    }
}

// Populate an M x M grid with P random packets (1 <= P <= M*M) for a one-to-one routing problem:
// P distinct source nodes each hold 1 packet with a unique destination among the N = M*M nodes.
static int populate_random_one_to_one(Node **grid, int M, int P, unsigned int seed, bool *expected_dest) {
    int N = M * M;
    int *src = (int *)malloc((size_t)N * sizeof(int));
    int *dst = (int *)malloc((size_t)N * sizeof(int));
    if (!src || !dst) {
        fprintf(stderr, "Error: failed to allocate permutation arrays\n");
        exit(EXIT_FAILURE);
    }

    for (int i = 0; i < N; i++) {
        src[i] = i;
        dst[i] = i;
    }

    srand(seed);
    shuffle_array(src, N);
    shuffle_array(dst, N);

    for (int i = 0; i < P; i++) {
        int s = src[i];
        int d = dst[i];
        grid[s / M][s % M].pkt = (Packet){
            .id = i,
            .dest_r = d / M,
            .dest_c = d % M,
            .valid = true
        };
        expected_dest[d] = true;
    }

    free(src);
    free(dst);
    return P;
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

// Compute theoretical Phase 1 bound for Shearsort (column-snakelike) + odd-column reversal:
// B * (2 * ceil(log2(B)) + 1) + (B - 1) steps for B >= 2, and 0 for B <= 1.
static int phase1_theoretical_bound(int B) {
    if (B <= 1) return 0;
    int ceil_logB = 0;
    int v = 1;
    while (v < B) {
        v <<= 1;
        ceil_logB++;
    }
    return B * (2 * ceil_logB + 1) + (B - 1);
}

int main(int argc, char *argv[]) {
    int M = 0;
    int q = 0;
    int P = 0;
    int mode = 1; // 1 = random one-to-one, 2 = manual input
    unsigned int seed = (unsigned int)time(NULL);

    if (argc == 1) {
        // Interactive stdin mode
        printf("=== Deterministic Parallel Packet Routing (Queue Size 2q - 1) ===\n");
        printf("Note: q must divide M (1 <= q <= M) so the M x M mesh partitions into q^2 blocks of size (M/q) x (M/q).\n\n");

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

            printf("Enter block partition parameter q (1 <= q <= %d, divides %d): ", M, M);
            if (scanf("%d", &q) != 1) {
                fprintf(stderr, "Error: invalid input for q.\n");
                return EXIT_FAILURE;
            }
            if (q < 1 || q > M || M % q != 0) {
                printf("  Invalid q: require 1 <= q <= M and M divisible by q (got M=%d, q=%d). Please try again.\n", M, q);
                continue;
            }
            break;
        }

        printf("Select input mode:\n");
        printf("  1) Random one-to-one routing (P packets, 1 <= P <= %d)\n", M * M);
        printf("  2) Manual packet destinations\n");
        printf("Choice [1/2]: ");
        if (scanf("%d", &mode) != 1 || (mode != 1 && mode != 2)) {
            fprintf(stderr, "Error: invalid choice (expected 1 or 2).\n");
            return EXIT_FAILURE;
        }

        if (mode == 1) {
            int N = M * M;
            while (true) {
                printf("Enter number of packets P (1 <= P <= %d): ", N);
                if (scanf("%d", &P) != 1) {
                    fprintf(stderr, "Error: invalid input for P.\n");
                    return EXIT_FAILURE;
                }
                if (P < 1 || P > N) {
                    printf("  Invalid P: require 1 <= P <= %d (got P=%d). Please try again.\n", N, P);
                    continue;
                }
                break;
            }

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
    } else if (argc >= 3 && argc <= 5) {
        // Non-interactive CLI mode: ./packet_routing M q [P] [seed]
        M = atoi(argv[1]);
        q = atoi(argv[2]);
        if (M <= 0 || q < 1 || q > M || M % q != 0) {
            fprintf(stderr,
                    "Error: require M > 0, 1 <= q <= M, and M divisible by q (got M=%d, q=%d).\n",
                    M, q);
            return EXIT_FAILURE;
        }
        int N = M * M;
        P = (argc >= 4) ? atoi(argv[3]) : N;
        if (P < 1 || P > N) {
            fprintf(stderr, "Error: require 1 <= P <= %d (got P=%d).\n", N, P);
            return EXIT_FAILURE;
        }
        if (argc == 5) {
            seed = (unsigned int)strtoul(argv[4], NULL, 10);
        }
    } else {
        fprintf(stderr, "Usage:\n");
        fprintf(stderr, "  %s                  (interactive stdin mode)\n", argv[0]);
        fprintf(stderr, "  %s M q [P] [seed]   (CLI random one-to-one mode; q divides M, 1 <= P <= M*M)\n", argv[0]);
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
        total_packets = populate_random_one_to_one(grid, M, P, seed, expected_dest);
    } else {
        total_packets = populate_manual(grid, M, expected_dest);
        printf("\n");
    }

    printf("=== Configuration ===\n");
    printf("Grid: %dx%d (N = %d) | Packets: %d | q = %d | Block size: %dx%d | Queue cap: %d\n",
           M, M, M * M, total_packets, q, B, B, q_cap);
    if (mode == 1) {
        printf("Mode: Random one-to-one (seed = %u) | OpenMP max threads: %d\n\n",
               seed, omp_get_max_threads());
    } else {
        printf("Mode: Manual input | OpenMP max threads: %d\n\n", omp_get_max_threads());
    }

    if (M <= 16) {
        printf("Initial grid (dest_r, dest_c):\n");
        mesh_print_phase1(grid, M);
        printf("\n");
    }

    // Phase 1: Parallel block sort into column-major order (Shearsort + local odd-col reversal)
    double t1_start = omp_get_wtime();
    int phase1_steps = phase1_block_sort(grid, M, q);
    double t1_end = omp_get_wtime();

    if (M <= 16) {
        printf("After Phase 1 (block column-major sort):\n");
        mesh_print_phase1(grid, M);
        printf("\n");
    }

    // Phase 2: Parallel synchronous greedy routing
    double t2_start = omp_get_wtime();
    RoutingStats stats = phase2_greedy_route(grid, M);
    double t2_end = omp_get_wtime();

    if (M <= 16) {
        printf("After Phase 2 (delivered packets):\n");
        mesh_print_delivered(grid, M);
        printf("\n");
    }

    bool ok = verify_delivery(grid, M, expected_dest, total_packets);

    printf("=== Results ===\n");
    printf("Phase 1 time:    %.6f s\n", t1_end - t1_start);
    printf("Phase 2 time:    %.6f s\n", t2_end - t2_start);
    printf("Phase 1 steps:   %d (theoretical bound: B(2log(B)+1) + (B-1) = %d)\n",
           phase1_steps, phase1_theoretical_bound(B));
    printf("Phase 2 steps:   %d (theoretical bound: 2M - 2 = %d)\n", stats.steps, 2 * M - 2);
    printf("Total steps:     %d\n", phase1_steps + stats.steps);
    printf("Max queue size:  %d (per-edge capacity = %d)\n", stats.max_queue_size, q_cap);
    printf("Verification:    %s\n", ok ? "PASSED (all packets delivered correctly)" : "FAILED");

    free(expected_dest);
    mesh_free(grid, M);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
