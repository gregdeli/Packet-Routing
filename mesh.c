#include "mesh.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>

Node** mesh_create(int M, int q){
    int cap = 2 * q - 1;
    Node **grid = (Node**)malloc(M * sizeof(Node*));
    for(int r = 0; r < M; r++){
        grid[r] = (Node*)calloc(M, sizeof(Node));
        for(int c = 0; c < M; c++){
            grid[r][c].pkt = empty_packet();
            grid[r][c].pass_e = empty_packet();
            grid[r][c].pass_w = empty_packet();
            grid[r][c].in_n = empty_packet();
            grid[r][c].in_s = empty_packet();
            grid[r][c].in_e = empty_packet();
            grid[r][c].in_w = empty_packet();
            grid[r][c].delivered = empty_packet();
            grid[r][c].q_cap = cap;
            grid[r][c].q_size = 0;
            grid[r][c].queue = (Packet*)malloc(cap * sizeof(Packet));
        }
    }
    return grid;
}

void mesh_free(Node **grid, int M) {
    for (int r = 0; r < M; r++) {
        for (int c = 0; c < M; c++) {
            free(grid[r][c].queue);
        }
        free(grid[r]);
    }
    free(grid);
}

void node_push_queue(Node *n, Packet p){
    if (n->q_size >= n->q_cap){
        fprintf(stderr, "Error: Queue overflow (cap %d exceeded)\n", n->q_cap);
        exit(EXIT_FAILURE);
    }
    n->queue[n->q_size++] = p;
}

void mesh_print_phase1(Node **grid, int M){
    for (int r = 0; r < M; r++){
        for (int c = 0; c < M; c++){
            Packet p = grid[r][c].pkt;
            if (p.valid) printf("(%2d,%2d) ", p.dest_r, p.dest_c);
            else printf("  ---   ");
        }
        printf("\n");
    }
}

void mesh_print_delivered(Node **grid, int M) {
    for (int r = 0; r < M; r++) {
        for (int c = 0; c < M; c++) {
            Packet p = grid[r][c].delivered;
            if (p.valid) printf("(%2d,%2d) ", p.dest_r, p.dest_c);
            else         printf("  ---   ");
        }
        printf("\n");
    }
}

// Test
// int main(void) {
//     int M = 4, q = 2; // q_cap = 2*2 - 1 = 3
//     Node **grid = mesh_create(M, q);

//     // 1. Check initialization
//     for (int r = 0; r < M; r++) {
//         for (int c = 0; c < M; c++) {
//             assert(!grid[r][c].pkt.valid);
//             assert(!grid[r][c].delivered.valid);
//             assert(grid[r][c].q_size == 0);
//             assert(grid[r][c].q_cap == 3);
//         }
//     }

//     // 2. Test printing
//     grid[0][0].pkt = (Packet){0, 3, 2, true};
//     grid[3][2].delivered = (Packet){0, 3, 2, true};
//     printf("Phase 1:\n");
//     mesh_print_phase1(grid, M);
//     printf("\nDelivered:\n");
//     mesh_print_delivered(grid, M);

//     // 3. Test queue pushes up to capacity
//     for (int i = 0; i < 3; i++) {
//         node_push_queue(&grid[1][1], (Packet){i, i, i, true});
//     }
//     assert(grid[1][1].q_size == 3);
//     assert(grid[1][1].queue[2].id == 2);

//     // 4. Free everything (ASan will catch leaks if any)
//     mesh_free(grid, M);
//     printf("\nAll mesh tests passed!\n");
//     return 0;
// }
