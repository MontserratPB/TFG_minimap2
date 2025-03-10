// metrics.c
#include "metrics.h"
#include <stdbool.h>

// Get the number of threads
int max_num_threads;

// Global arrays for metrics
bool* acceded;
int* num_collisions;
int* num_index_accesses;
int* num_exact_matches;
int* num_mm_matched;
int* total_num_mm;
double* exec_real_time_seeding;

void set_num_threads(int num_threads){
    max_num_threads = num_threads;
    acceded = (bool*)malloc(max_num_threads * sizeof(bool));
    num_collisions = (int*)malloc(max_num_threads * sizeof(int));
    num_index_accesses = (int*)malloc(max_num_threads * sizeof(int));
    num_exact_matches = (int*)malloc(max_num_threads * sizeof(int));
    num_mm_matched = (int*)malloc(max_num_threads * sizeof(int));
    total_num_mm = (int*)malloc(max_num_threads * sizeof(int));
    exec_real_time_seeding = (double*)malloc(max_num_threads * sizeof(double));

    for (int i = 0; i < max_num_threads; i++) {
        num_collisions[i] = 0;
        num_index_accesses[i] = 0;
        num_exact_matches[i] = 0;
        num_mm_matched[i] = 0;
        total_num_mm[i] = 0;
        exec_real_time_seeding[i] = 0;
        acceded[i] = false;
    }
}