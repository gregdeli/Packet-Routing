#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <time.h>
#include <omp.h>
#include "mesh.h"
#include "block_sort.h"
#include "routing.h"

// Populate an M x M grid with a random one-to-one permutation of destinations
static void populate_random_permutation(Node **grid, int M, unsigned int seed) {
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
            idx++;
        }
    }

    free(perm);
}

// Verify that every node (r, c) received the unique packet destined for (r, c)
static bool verify_delivery(Node **grid, int M) {
    int N = M * M;
    bool *seen = (bool *)calloc(N, sizeof(bool));
    if (!seen) {
        fprintf(stderr, "Error: failed to allocate verification array\n");
        exit(EXIT_FAILURE);
    }

    bool ok = true;
    for (int r = 0; r < M; r++) {
        for (int c = 0; c < M; c++) {
            Packet p = grid[r][c].delivered;
            if (!p.valid || p.dest_r != r || p.dest_c != c || p.id < 0 || p.id >= N || seen[p.id]) {
                fprintf(stderr, "Verification failed at (%d, %d): valid=%d id=%d dest=(%d,%d)\n",
                        r, c, p.valid, p.id, p.dest_r, p.dest_c);
                ok = false;
            } else {
                seen[p.id] = true;
            }
        }
    }

    free(seen);
    return ok;
}

int main(int argc, char *argv[]) {
    int M = 8;
    int q = 2;
    unsigned int seed = (unsigned int)time(NULL);

    if (argc >= 3) {
        M = atoi(argv[1]);
        q = atoi(argv[2]);
        if (argc >= 4) {
            seed = (unsigned int)strtoul(argv[3], NULL, 10);
        }
    } else if (argc != 1) {
        fprintf(stderr, "Usage: %s [M q [seed]]\n", argv[0]);
        return EXIT_FAILURE;
    }

    if (M <= 0 || q < 1 || q > M || M % q != 0) {
        fprintf(stderr, "Error: require M > 0, 1 <= q <= M, and M divisible by q (got M=%d, q=%d)\n", M, q);
        return EXIT_FAILURE;
    }

    int B = M / q;
    int q_cap = 2 * q - 1;

    printf("=== Deterministic Parallel Packet Routing ===\n");
    printf("Grid: %dx%d (N = %d) | q = %d | Block size: %dx%d | Queue cap: %d\n",
           M, M, M * M, q, B, B, q_cap);
    printf("OpenMP max threads: %d | Seed: %u\n\n", omp_get_max_threads(), seed);

    Node **grid = mesh_create(M, q);
    populate_random_permutation(grid, M, seed);

    if (M <= 8) {
        printf("Initial grid (dest_r, dest_c):\n");
        mesh_print_phase1(grid, M);
        printf("\n");
    }

    // Phase 1: Parallel block sort into column-major order
    double t1_start = omp_get_wtime();
    phase1_block_sort(grid, M, q);
    double t1_end = omp_get_wtime();

    if (M <= 8) {
        printf("After Phase 1 (block column-major sort):\n");
        mesh_print_phase1(grid, M);
        printf("\n");
    }

    // Phase 2: Parallel synchronous greedy routing
    double t2_start = omp_get_wtime();
    RoutingStats stats = phase2_greedy_route(grid, M);
    double t2_end = omp_get_wtime();

    if (M <= 8) {
        printf("After Phase 2 (delivered packets):\n");
        mesh_print_delivered(grid, M);
        printf("\n");
    }

    bool ok = verify_delivery(grid, M);

    printf("=== Results ===\n");
    printf("Phase 1 time:    %.6f s\n", t1_end - t1_start);
    printf("Phase 2 time:    %.6f s\n", t2_end - t2_start);
    printf("Phase 2 steps:   %d (theoretical bound <= %d)\n", stats.steps, 2 * M - 2);
    printf("Max queue size:  %d (capacity = %d)\n", stats.max_queue_size, q_cap);
    printf("Verification:    %s\n", ok ? "PASSED (all packets delivered correctly)" : "FAILED");

    mesh_free(grid, M);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
