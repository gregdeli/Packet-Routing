#ifndef MESH_H
#define MESH_H
#include <stdbool.h>

typedef struct{
    int id;
    int dest_r;
    int dest_c;
    bool valid;
} Packet;

typedef struct{
    // Phase 1
    Packet pkt; // Single packet slot during block sorting

    // Phase 2
    // Horizontal pass-through registers
    Packet pass_e;
    Packet pass_w;

    // Per-edge vertical queues (capacity 2q - 1 each)
    Packet *q_north;
    int qn_size;

    Packet *q_south;
    int qs_size;
    
    int q_cap;
    Packet in_n, in_s, in_e, in_w;
    Packet delivered;
} Node;

static inline Packet empty_packet(void){
    Packet p = {-1, -1, -1, false};
    return p;
}

Node** mesh_create(int M, int q);
void mesh_free(Node **grid, int M);
void node_push_north(Node *n, Packet p);
void node_push_south(Node *n, Packet p);
void mesh_print_phase1(Node **grid, int M);
void mesh_print_delivered(Node **grid, int M);

#endif