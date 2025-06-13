// metrics.c
#include "metrics.h"
#include <stdbool.h>
#include <stdint.h>

// Get the number of threads
int max_num_threads;

// Global arrays for metrics
bool* accessed;
uint64_t* num_collisions;
uint64_t* accesses_wo_collisions; 
uint64_t* accesses_w1_collision; 
uint64_t* accesses_w2to3_collisions; 
uint64_t* accesses_w4to7_collisions;
uint64_t* accesses_w8to15_collisions;
uint64_t* accesses_w16to31_collisions;
uint64_t* accesses_w32andmore_collisions;
uint64_t* num_index_accesses;
uint64_t* num_exact_matches;
uint64_t* num_mm_matched;
uint64_t* total_num_mm;
uint64_t* exec_real_time_seeding;
uint64_t* exec_real_time_lookup;
uint64_t* exec_real_time_chaining;
uint64_t* exec_real_time_alignment;

int num_counters;
int group_counters;
uint64_t* cycles;
uint64_t* instructions;
uint64_t* all_loads;
uint64_t* all_stores;
uint64_t* llc_references;
uint64_t* llc_misses;
uint64_t* cache_references;
uint64_t* cache_misses;
uint64_t* branch_instructions;
uint64_t* branch_misses;
uint64_t* retired_branch_instructions;
uint64_t* mispredicted_branch_instructions;
uint64_t* stlb_miss_loads;
uint64_t* stlb_miss_stores;

// Topdown metrics
TopdownCounters* td_counters;

void set_metrics_values(int num_threads, int n_counters) {
    max_num_threads = num_threads;
    num_counters = n_counters;
    accessed = (bool*)malloc(max_num_threads * sizeof(bool));
    num_collisions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_wo_collisions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w1_collision = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w2to3_collisions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w4to7_collisions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w8to15_collisions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w16to31_collisions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w32andmore_collisions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    num_index_accesses = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    num_exact_matches = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    num_mm_matched = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    total_num_mm = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    exec_real_time_seeding = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    exec_real_time_lookup = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    exec_real_time_chaining = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    exec_real_time_alignment = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    cycles = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    instructions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    all_loads = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    all_stores = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    llc_references = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    llc_misses = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    cache_references = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    cache_misses = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    branch_instructions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    branch_misses = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    retired_branch_instructions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    mispredicted_branch_instructions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    stlb_miss_loads = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    stlb_miss_stores = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));

    // Initialize the topdown metrics arrays
    td_counters = (TopdownCounters*)malloc(max_num_threads * sizeof(TopdownCounters));

    // Initialize all arrays to zero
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
        exec_real_time_chaining[i] = 0;
        exec_real_time_alignment[i] = 0;
        accessed[i] = false;
        cycles[i] = 0;
        instructions[i] = 0;
        all_loads[i] = 0;
        all_stores[i] = 0;
        llc_references[i] = 0;
        llc_misses[i] = 0;
        cache_references[i] = 0;
        cache_misses[i] = 0;
        branch_instructions[i] = 0;
        branch_misses[i] = 0;
        retired_branch_instructions[i] = 0;
        mispredicted_branch_instructions[i] = 0;
        stlb_miss_loads[i] = 0;
        stlb_miss_stores[i] = 0;
        
        td_counters[i].cycles = 0;
        td_counters[i].instructions = 0;
        td_counters[i].cache_misses = 0;
        td_counters[i].slots = 0;
        td_counters[i].uops_retired = 0;
        td_counters[i].backend_slots = 0;
        td_counters[i].bad_spec_slots = 0;
        td_counters[i].memory_slots = 0;
    }
}