// metrics.c
#include "metrics.h"
#include <stdbool.h>

// Get the number of threads
int max_num_threads;

// Global arrays for metrics
bool* accessed;
int* num_collisions;
int* accesses_wo_collisions; 
int* accesses_w1_collision; 
int* accesses_w2to3_collisions; 
int* accesses_w4to7_collisions;
int* accesses_w8to15_collisions;
int* accesses_w16to31_collisions;
int* accesses_w32andmore_collisions;
int* num_index_accesses;
int* num_exact_matches;
int* num_mm_matched;
int* total_num_mm;
__uint64_t* exec_real_time_seeding;
__uint64_t* exec_real_time_lookup;
__uint64_t* cycles;
__uint64_t* instructions;

void set_num_threads(int num_threads){
    max_num_threads = num_threads;
    accessed = (bool*)malloc(max_num_threads * sizeof(bool));
    num_collisions = (int*)malloc(max_num_threads * sizeof(int));
    accesses_wo_collisions = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w1_collision = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w2to3_collisions = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w4to7_collisions = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w8to15_collisions = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w16to31_collisions = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w32andmore_collisions = (int*)malloc(max_num_threads * sizeof(int));
    num_index_accesses = (int*)malloc(max_num_threads * sizeof(int));
    num_exact_matches = (int*)malloc(max_num_threads * sizeof(int));
    num_mm_matched = (int*)malloc(max_num_threads * sizeof(int));
    total_num_mm = (int*)malloc(max_num_threads * sizeof(int));
    exec_real_time_seeding = (__uint64_t*)malloc(max_num_threads * sizeof(__uint64_t));
    exec_real_time_lookup = (__uint64_t*)malloc(max_num_threads * sizeof(__uint64_t));
    cycles = (__uint64_t*)malloc(max_num_threads * sizeof(__uint64_t));
    instructions = (__uint64_t*)malloc(max_num_threads * sizeof(__uint64_t));

    for (int i = 0; i < max_num_threads; i++) {
        num_collisions[i] = 0;
        accesses_wo_collisions[i] = 0;
        accesses_w1_collision[i] = 0;
        accesses_w2to3_collisions[i] = 0;
        accesses_w4to7_collisions[i] = 0;
        accesses_w8to15_collisions[i] = 0;
        accesses_w16to31_collisions[i] = 0;
        accesses_w32andmore_collisions[i] = 0;
        num_index_accesses[i] = 0;
        num_exact_matches[i] = 0;
        num_mm_matched[i] = 0;
        total_num_mm[i] = 0;
        exec_real_time_seeding[i] = 0;
        exec_real_time_lookup[i] = 0;
        accessed[i] = false;
        cycles[i] = 0;
        instructions[i] = 0;
    }
}