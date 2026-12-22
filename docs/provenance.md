# Source history and limitations

## What is original

Sampo Paukkonen wrote the numerical search and checkpoint code in 2024. The mathematical work was carried out with Tuomas Sahlsten and Lauritz Streck. This edition starts a new Git history for a small selection of the research software.

The nine files under [original](../original/) are byte-for-byte copies from the directory `sum_product_tree` at revision `ed6e168d3bcb97c43d69059360d556c9514cb107` of the university GitLab repository, dated 15 January 2026. The [development record](../HISTORY.md) links the 2024 work to this later snapshot. They include the library and header, five block drivers and both numerical diagnostic programmes. The GitLab revision identifies the source snapshot. It does not identify the exact build used for each historical job.

The original library has SHA-256 digest `f8fa40541d7a8af315e26c02d191e646024449b537c448be7b719ff5300ab0d7`. The two diagnostic programmes are compiled unchanged by the test suite. The original library and block drivers are included as historical references. An unfinished function called `divide_data` refers to undeclared variables and lacks a closing brace. A separate `divide_process_stack` declaration has no matching definition in this snapshot.

## What the 2024 records preserve

The two GitLab diff exports identify file paths and changes. Their requested revisions and dates come from the original commit index. The exports contain no server receipt times. The following records preserve selected material for inspection without access to the university repository.

| Public record | Origin and handling |
| --- | --- |
| [May source change](../records/may-main.diff) | The `sum_product_tree/main.cpp` diff from `032a331b9f4ec2d1ac300041cf54c86f83aefcb8` on 10 May 2024, with file headers added. Its parent is `1a49bde6f4d6cad7d2f86925706fe4cc551abcba`. |
| [May debugging note](../records/may-tree.txt) | The newly added file `Debug data/complex_and_real_treee_from_value_list_with_S=3_m=1.md` from that diff, with the patch markers removed. The plain text preserves the spacing and the original labels. The note was later revised. |
| [May C++ excerpt](../records/may-binary.inc) | Lines 54–147 of the new side of that patch, including unchanged context. Both functions compile unchanged inside a namespace in the new test harness. The test supplies the factors and compares the output with the note. |
| [August driver changes](../records/august-drivers.diff) | All 15 file changes from `47219d8fca226a1db202eff42671c85b48ddd496` on 22 August 2024. The hunks are in export order with file headers added. |

These are historical working files. The May timing code reuses the first measurement for the second method, so it cannot establish a speed-up. The August drivers kept arguments of 5,760 for blocks 1–10 and 960 for blocks 11–15. These are program arguments. The time limits quoted in this project come from the diary and Slurm requests. Some drivers changed again later, including [block 15](../original/block_search_15.cpp).

The December comparison uses the supplied text of `search_library.cpp` at `390baaa23ed7ce7b888392f1205ab69c7c188de3`. That text also contains the unfinished `divide_data` function. The December file is not redistributed here. The exact executable behind each job remains unknown.

## What was prepared for this edition

The [buildable source](../src/search_library.cpp) uses selected functions from [the archived library](../original/search_library.cpp). Line references in the buildable source identify the corresponding original sections. The demonstration header, CMake project, example driver, test harnesses, chart, selection of historical excerpts and explanatory text were prepared with AI assistance. The excerpts themselves retain the original C++.

| Original lines | Purpose |
| --- | --- |
| 33–37, 53–106, 110–172, 230–239 | Constants, mask, frequency table and memoised evaluation |
| 411–440, 511–533, 538–579, 613–655 | Threshold test, division modulo a power of three, nine lifts and parallel maxima |
| 679–710, 816–836, 839–851, 860–878 | Queue and maximum files, summary updates |
| 880–1111, 1294–1344 | Time budget, batch loop and continuation by filename |

The buildable selection replaces a shared write by all workers with `omp_get_max_threads()` for sizing per-thread storage. Parallel reads of precomputed maps use `.at()`. Other edits trim whitespace, select the required includes and aliases, omit unused variables and match the reduction loop counter to the signed thread count. The demo limits parallelism, avoids nested teams and uses one thread if MPFR lacks thread-local storage.

The mathematical recurrence, descendant spacing, threshold checks and timing decisions follow the January 2026 archive. See [the numerical notes](numerics.md) for the distinction between the two historical spacing conventions. The surviving source uses MPFR C++ at the active default precision. The cluster precision setting is unconfirmed.

## What can be checked locally

The [fixture](../tests/saved_points.csv) reorders 19 original CSV records as `S,m,value`. The restart test reconstructs a one-row checkpoint using one logged input. It exercises the real write and resume routines without the private research data. The local build was tested on Linux with GCC 14.2, MPFR 4.2.2 and MPFR C++ 3.7.1.

A separate check against the private archive reproduced 3,486 distinct running-maximum records from 147 logs outside the failed-run directory to six significant digits. The script for repeating that larger check is included for anyone with access to the original archive.

```sh
python3 tests/from_logs.py build/check_values path/to/Run_datas.zip
```

## Boundaries of the restart scheme

The queue is a list of batches, consumed at the front and extended at the back. A CSV row stores the depth followed by candidate indices. At batch boundaries the loop checks for an hourly save or a remaining budget of 22 to 25 minutes. An iteration can pass through that window. There is no unconditional final save. On continuation the threshold is fixed at 0.0001 and the running maximum starts afresh.

The historical writer removes the old file before renaming its replacement. The queue and maximum files are updated separately. A production revision should check every write, retain a previous complete generation and commit all associated state together. The restart test uses a disposable directory.
