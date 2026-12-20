#ifndef ROUTING_H
#define ROUTING_H

#include "mesh.h"

typedef struct{
    int steps;
    int max_queue_size;
} RoutingStats;

// Synchronous parallel greedy routing 
RoutingStats phase2_greedy_route(Node **grid, int M);

#endif