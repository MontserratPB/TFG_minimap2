#ifndef METRICS_H
#define METRICS_H

#include <pthread.h>
#include <stdlib.h>
#include <stdbool.h>

// Get the number of threads
extern int max_num_threads;

// Global arrays for metrics
extern bool* accessed;   // Array to store if a thread has accessed the index
extern int* num_collisions; // Array to store the avg number of collisions per access to the index
extern int* accesses_wo_collisions; // Array to store the number of accesses to the index without collisions
extern int* accesses_w1_collision; // Array to store the number of accesses to the index with 1 collision
extern int* accesses_w2_collisions; // Array to store the number of accesses to the index with 2 collisions
extern int* accesses_w4_collisions; // Array to store the number of accesses to the index with 4 collisions
extern int* accesses_w8_collisions; // Array to store the number of accesses to the index with 8 collisions
extern int* accesses_w16_collisions; // Array to store the number of accesses to the index with 16 collisions
extern int* accesses_w32_collisions; // Array to store the number of accesses to the index with 32 collisions
extern int* accesses_w64_collisions; // Array to store the number of accesses to the index with 64 collisions
extern int* accesses_wmore32_collisions; // Array to store the number of accesses to the index with more than 32 collisions
extern int* accesses_wnoninc_collisions; // Array to store the number of accesses to the index with non includes # of coll
extern int* num_index_accesses; // Array to store the number of accesses to the index per thread
extern int* num_exact_matches; // Array to store the number of exact matches per thread
extern int* num_mm_matched; // Array to store the number of queries matched per thread
extern int* total_num_mm; // Array to store the total number of minimizers per thread
extern double* exec_real_time_seeding; // Array to store the execution time of the seeding per thread
extern double* exec_real_time_lookup; // Array to store the execution time of the seeds lookup per thread

void set_num_threads(int num_threads);

#endif // METRICS_H