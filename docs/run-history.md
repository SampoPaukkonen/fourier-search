# One checkpoint, three jobs

On 6 September 2024 I split the pending work for block 14. The last recorded checkpoint write followed iteration 664 and took 19.291 seconds. At the start of the next iteration the log recorded 779 batches containing 61,450,339 indices.

| Part | Batches at restart | Inputs at restart | Runs counted | Summed iteration time |
| --- | ---: | ---: | ---: | ---: |
| [14.1](../original/block_search_14_1.cpp) | 389 | 30,052,273 | 11 | 86.10 h |
| [14.2](../original/block_search_14_2.cpp) | 389 | 31,323,240 | 19 | 483.76 h |
| [14.3](../original/block_search_14_3.cpp) | 1 | 74,826 | 1 | 59.10 s |
| Total | 779 | 61,450,339 | 31 | 569.88 h |

**Why the last line of the log would have misled me.** The previous job completed three more iterations after saving. Those iterations generated further work. Its final summary reported 61,599,438 pending inputs, which is 149,099 more than the three new jobs started with. The new totals match the saved state. Checking that each index occurred exactly once would also require the original lists.

## Where the two large parts diverged

Up to and including depth 38, the two parts accumulated 64.19 and 57.51 hours respectively. From depth 40 onward they recorded 21.91 and 426.26 hours. Part 14.2 spent 201.53 hours at depth 46 alone, more than twice the entire recorded iteration time of part 14.1.

Each retained input could generate further candidates. The timings show where the extra work accumulated. They leave open why these particular inputs behaved differently. All three parts eventually reported empty queues.

The [aggregate CSV](block-14.csv) groups completed iterations by part and parent depth. The last column is the sum of the millisecond timers in the logs. Divide by 3,600,000 for hours. `processed_entries` adds the sizes of batches when processed, so it can include work repeated after a restart. Missing depths have no recorded iterations. The timers exclude checkpoint writes. The figures also exclude scheduler waiting and logs filed as failed. Jobs overlapped, so these sums cannot be interpreted as elapsed calendar time or CPU-hours.

## The machine and the jobs

I ran the computation on the University of Helsinki’s Ukko cluster. [One Slurm script](ukko.slurm.txt) requests 128 CPUs, 300G of memory and a two-day limit. Other jobs had eight-hour limits. These figures describe requested resources. I used OpenMP within each allocation.

The diary records eight-hour submissions for the three parts on 6 September. The surviving C++ drivers specify 48, 48 and 8 hours, consistent with later runs. Each driver reads a different checkpoint and writes a separate maximum. The original splitting routine and the three corresponding Slurm scripts are missing from this snapshot.

The Slurm excerpt shows how the library was built with GCC 13.2, MPFR 4.2.1 and MPFR C++ 3.7.1. Personal notifications have been removed and the cluster-specific include directory is represented by `MPFR_CXX_INCLUDE`. This is a historical example for reading.
