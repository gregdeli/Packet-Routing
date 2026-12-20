#include "routing.h"
#include <stdlib.h>
#include <omp.h>

// Handle a packet that just arrived at node n, at coords (r,c)
static void handle_arrival(Node *n, Packet p, int r, int c, int from_dir) {
    if (!p.valid) return;

    // Horizontal pass-through (hasn't reached destination column yet)
    if (from_dir == 0 && p.dest_c > c) { // arrived from West, keep going East
        n->pass_e = p;
        return;
    }
    if (from_dir == 1 && p.dest_c < c) { // arrived from East, keep going West
        n->pass_w = p;
        return;
    }

    // Reached destination column (or arrived vertically)
    if (p.dest_r == r && p.dest_c == c) {
        n->delivered = p;
    } else {
        node_push_queue(n, p);
    }
}

RoutingStats phase2_greedy_route(Node **grid, int M){
    RoutingStats stats = {0, 0};

    // Initialize phase 2
    #pragma omp parallel for collapse(2) schedule(static)
    for (int r = 0; r < M; r++){
        for (int c = 0; c < M; c++){
            Node *n = &grid[r][c];
            Packet p = n->pkt;
            n->pkt = empty_packet();
            if (!p.valid) continue;

            if (p.dest_r == r && p.dest_c == c) {
                n->delivered = p;
            }
            else if(p.dest_c > c){
                n->pass_e = p;
            }
            else if(p.dest_c < c){
                n->pass_w = p;
            }
            else{
                node_push_queue(n, p);
            }
        }
    }

    // Synchronous clock loop
    while(true){
        int active = 0;
        #pragma omp parallel for collapse(2) reduction(+:active)
        for (int r = 0; r < M; r++) {
            for (int c = 0; c < M; c++) {
                Node *n = &grid[r][c];
                active += n->q_size + (n->pass_e.valid ? 1 : 0) + (n->pass_w.valid ? 1 : 0);
            }
        }
        if (active == 0) break;

        stats.steps++;

        // SEND
        #pragma omp parallel for collapse(2) schedule(static)
        for (int r = 0; r < M; r++) {
            for (int c = 0; c < M; c++) {
                Node *n = &grid[r][c];

                // Horizontal pass-through
                if (n->pass_e.valid) {
                    grid[r][c + 1].in_w = n->pass_e;
                    n->pass_e = empty_packet();
                }
                if (n->pass_w.valid) {
                    grid[r][c - 1].in_e = n->pass_w;
                    n->pass_w = empty_packet();
                }

                // Vertical routing from queue (farthest-first priority)
                int best_s = -1, dist_s = -1;
                int best_n = -1, dist_n = -1;

                for (int i = 0; i < n->q_size; i++) {
                    Packet p = n->queue[i];
                    if (p.dest_r > r){
                        int d = p.dest_r - r;
                        if (d > dist_s) { dist_s = d; best_s = i; }
                    }
                    else if (p.dest_r < r){
                        int d =  r - p.dest_r;
                        if (d > dist_n) { dist_n = d; best_n = i; }
                    }
                }

                if (best_s != 1){
                    grid[r + 1][c].in_n = n->queue[best_s];
                    n->queue[best_s].valid = false;
                }
                if (best_n != 1){
                    grid[r - 1][c].in_s = n->queue[best_n];
                    n->queue[best_n].valid = false;
                }

                // Compact remaining queue
                if (best_s != -1 || best_n != -1){
                    int write = 0;
                    for (int i = 0; i < n->q_size; i++) {
                        if (n->queue[i].valid) n->queue[write++] = n->queue[i];
                    }
                    n->q_size = write;
                }
            }
        }

        // RECEIVE
        int step_max_q = 0;
        #pragma omp parallel for collapse(2) reduction(max:step_max_q) schedule(static)
        for (int r = 0; r < M; r++) {
            for (int c = 0; c < M; c++) {
                Node *n = &grid[r][c];

                Packet west = n->in_w, east = n->in_e, north = n->in_n, south = n->in_s;
                n->in_w = n->in_e = n->in_n = n->in_s = empty_packet();

                handle_arrival(n, west, r, c, 0);
                handle_arrival(n, east, r, c, 1);
                handle_arrival(n, north, r, c, 2);
                handle_arrival(n, south, r, c, 3);

                if (n->q_size > step_max_q) step_max_q = n->q_size;
            }
        }

        if (step_max_q > stats.max_queue_size) {
            stats.max_queue_size = step_max_q;
        }
    }

    return stats;
}