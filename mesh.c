#include "mesh.h"
#include <stdio.h>
#include <stdlib.h>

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
            grid[r][c].qn_size = 0;
            grid[r][c].qs_size = 0;
            grid[r][c].q_north = (Packet*)malloc(cap * sizeof(Packet));
            grid[r][c].q_south = (Packet*)malloc(cap * sizeof(Packet));
        }
    }
    return grid;
}

void mesh_free(Node **grid, int M) {
    for (int r = 0; r < M; r++) {
        for (int c = 0; c < M; c++) {
            free(grid[r][c].q_north);
            free(grid[r][c].q_south);
        }
        free(grid[r]);
    }
    free(grid);
}

void node_push_north(Node *n, Packet p){
    if (n->qn_size >= n->q_cap){
        fprintf(stderr, "Error: North queue overflow (cap %d exceeded)\n", n->q_cap);
        exit(EXIT_FAILURE);
    }
    n->q_north[n->qn_size++] = p;
}

void node_push_south(Node *n, Packet p){
    if (n->qs_size >= n->q_cap){
        fprintf(stderr, "Error: South queue overflow (cap %d exceeded)\n", n->q_cap);
        exit(EXIT_FAILURE);
    }
    n->q_south[n->qs_size++] = p;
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
