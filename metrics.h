#ifndef METRICS_H
#define METRICS_H

#include <pthread.h>
#include <stdlib.h>
#include <stdbool.h>

// Get the number of threads
extern int max_num_threads;

// Global arrays for metrics
extern bool* acceded;   // Array to store if a thread has accessed the index
extern int* num_collisions; // Array to store the avg number of collisions per access to the index
extern int* num_index_accesses; // Array to store the number of accesses to the index per thread
extern int* num_exact_matches; // Array to store the number of exact matches per thread
extern int* num_mm_matched; // Array to store the number of queries matched per thread
extern int* total_num_mm; // Array to store the total number of minimizers per thread
extern double* exec_real_time_seeding; // Array to store the execution time per thread

void set_num_threads(int num_threads);

#endif // METRICS_H