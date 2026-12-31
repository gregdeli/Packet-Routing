#include "routing.h"

// Route a packet that just arrived at (r, c) from from_dir (0=W, 1=E, 2=N, 3=S)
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
    } else if (p.dest_r > r) {
        node_push_south(n, p);
    } else {
        node_push_north(n, p);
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
            else if (p.dest_c > c){
                n->pass_e = p;
            }
            else if (p.dest_c < c){
                n->pass_w = p;
            }
            else if (p.dest_r > r){
                node_push_south(n, p);
            }
            else {
                node_push_north(n, p);
            }
        }
    }

    // Synchronous loop
    while(true){
        int active = 0;
        int pre_max_q = 0;
        #pragma omp parallel for collapse(2) reduction(+:active) reduction(max:pre_max_q)
        for (int r = 0; r < M; r++) {
            for (int c = 0; c < M; c++) {
                Node *n = &grid[r][c];
                active += n->qn_size + n->qs_size + (n->pass_e.valid ? 1 : 0) + (n->pass_w.valid ? 1 : 0);
                int local_max = (n->qn_size > n->qs_size) ? n->qn_size : n->qs_size;
                if (local_max > pre_max_q) pre_max_q = local_max;
            }
        }
        if (pre_max_q > stats.max_queue_size) stats.max_queue_size = pre_max_q;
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

                // South-bound queue (farthest-first: largest dest_r)
                if (n->qs_size > 0) {
                    int best_s = 0;
                    for (int i = 1; i < n->qs_size; i++) {
                        if (n->q_south[i].dest_r > n->q_south[best_s].dest_r) {
                            best_s = i;
                        }
                    }
                    grid[r + 1][c].in_n = n->q_south[best_s];
                    n->q_south[best_s] = n->q_south[--n->qs_size];
                }

                // North-bound queue (farthest-first: smallest dest_r)
                if (n->qn_size > 0) {
                    int best_n = 0;
                    for (int i = 1; i < n->qn_size; i++) {
                        if (n->q_north[i].dest_r < n->q_north[best_n].dest_r) {
                            best_n = i;
                        }
                    }
                    grid[r - 1][c].in_s = n->q_north[best_n];
                    n->q_north[best_n] = n->q_north[--n->qn_size];
                }
            }
        }

        // RECEIVE
        int step_max_q = 0;
        #pragma omp parallel for collapse(2) reduction(max:step_max_q) schedule(static)
        for (int r = 0; r < M; r++) {
            for (int c = 0; c < M; c++) {
                Node *n = &grid[r][c];

                Packet from_west = n->in_w, from_east = n->in_e, from_north = n->in_n, from_south = n->in_s;
                n->in_w = n->in_e = n->in_n = n->in_s = empty_packet();

                handle_arrival(n, from_west, r, c, 0);
                handle_arrival(n, from_east, r, c, 1);
                handle_arrival(n, from_north, r, c, 2);
                handle_arrival(n, from_south, r, c, 3);

                int local_max_q = (n->qn_size > n->qs_size) ? n->qn_size : n->qs_size;
                if (local_max_q > step_max_q) step_max_q = local_max_q;
            }
        }

        if (step_max_q > stats.max_queue_size) {
            stats.max_queue_size = step_max_q;
        }
    }

    return stats;
}
