# Development of the Fourier search

I wrote the original C++ software in 2024 without generative AI assistance and ran the computations on the University of Helsinki’s Ukko cluster. The underlying mathematics was joint work with Tuomas Sahlsten and Lauritz Streck. One of the optimisations I worked on came from Lauritz, as recorded on 21 June and in a [comment in the library](original/search_library.cpp#L854-L857).

The [2024 records](records/) contain a debugging note and selected changes from May and August. The [nine archived files](original/) come from January 2026. I used AI later to prepare the [runnable selection](src/), build files, tests and documentation. The [source notes](docs/provenance.md) describe what each folder contains.

## Finding a missing level

I used a small case, $S=3$ and $m=1$, to check my C++ implementation by hand. The first run printed six entries. The table ended at depth two. With the last level included, the program printed ten entries, including the four leaves I expected.

| Working note from 10 May 2024 | Cached states | Unnormalised sum of products of magnitudes |
| --- | ---: | ---: |
| [Stopping at depth 2](records/may-tree.txt#L75-L83) | 6 | 4.24458 |
| [Stopping at depth 3](records/may-tree.txt#L101-L113) | 10 | 14.1379 |

The [10 May change](records/may-main.diff) records two approaches. On the old side of the diff, the 7 May revision `1a49bde6` already had an explicit stack and a map of computed values. This is top-down dynamic programming with memoisation. Two paths reaching the same counts of divisions by two and three can reuse the same result. On 10 May I also tried a bottom-up implementation that indexed a full binary tree. That version still needed space for $2^{S-1}$ entries. The later library kept the stack and map.

To repeat the check, build as in the [README](README.md), then run

```sh
ctest --test-dir build -R may_trace -V
```

The [new test](tests/history.cpp) uses [two original functions](records/may-binary.inc) from the binary implementation to reproduce both sets of printed values. The test reconstructs the local factors and compares each of the 16 entries, including the real and imaginary parts. The [numerical notes](docs/numerics.md) explain how the second sum leads to the later value 0.110452373305.

## From one input to 15 blocks

I used a separate queue for batches of pending indices. The [22 August change](records/august-drivers.diff) switches all 15 numbered drivers to read saved work. For block 14 the change was one line.

```diff
-    initial_block_search(14, 960);
+    continuation_block_search(14, 960);
```

Each driver kept its existing numeric argument. The diary and Slurm scripts document the job limits. The driver change shows when I switched those entry points to continuation mode. Work on saving the queue was already under way.

## Selected milestones

Dates below are Git committer dates. The short IDs identify entries in the original university GitLab. The table combines commit messages with the selected source changes and the run diary.

| Date in 2024 | Original IDs | Development |
| --- | --- | --- |
| 7–11 May | `1a49bde6`, `032a331b`, `f1d40b01`, `74955156` | Memoisation, a binary comparison, OpenMP and a Python alternative. [Surviving evaluator](original/search_library.cpp#L110-L172) |
| 22–23 May | `36ab05e6`, `c8d54871` | A memory constraint led me to test divisibility as I went instead of storing a list of candidate indices in advance. |
| 5 June | `c0073841`, `8eb166ef` | Work on the memory used by the maximum calculation and debugging the C++ and Python results. |
| 19–21 June | `14d9fea9`, `73dd46ed` | Generating candidate lists for a given threshold and working on Lauritz’s optimisation idea. |
| 30–31 July | `46b41432`, `dd8c374d` | Beginning the conversion to MPFR C++. [Numerical diagnostics](docs/numerics.md) |
| 16–17 August | `1e5eb585`, `aee7d23a`, `4b5ab160` | Remote scripts, partitions and a run diary to monitor the blocks. [Example Slurm script](docs/ukko.slurm.txt) |
| 19–22 August | `adbd4fc8`, `47219d8f` | Adding the search library and header, then changing the block drivers to resume earlier work. [Continuation routine](original/search_library.cpp#L1294-L1344) |
| 3 September | `c590af24`, `92904bf0` | Adjusting the lower time bound for saving and editing the remote scripts. [Timing check](original/search_library.cpp#L928-L961) |

## One checkpoint, three jobs

In the Finnish run diary for **6 September 2024**, I recorded how I divided a checkpoint so I could submit the remaining work as separate jobs. Here is the first sentence from the entry at about 19:56.

> Blokki 14 jaettu kolmeen osaan; kahteen jotka ovat yhtä suuria ja yhteen joka sisältää vain yhden jäsenen Blokista 14.

In English, I had divided block 14 into two equally sized parts and a third containing a single entry. The unit of that split was a **row in the pending queue**. A row could contain thousands of inputs.

The three C++ drivers each name the checkpoint to read. The first log for each part records that same filename and the amount of work loaded.

| Original driver | Queue rows | Pending inputs |
| --- | ---: | ---: |
| [Part 14.1](original/block_search_14_1.cpp#L20-L25) | 389 | 30,052,273 |
| [Part 14.2](original/block_search_14_2.cpp#L20-L25) | 389 | 31,323,240 |
| [Part 14.3](original/block_search_14_3.cpp#L20-L25) | 1 | 74,826 |
| **Total** | **779** | **61,450,339** |

The totals agree with the checkpoint saved after iteration 664. The surviving drivers reflect later time budgets. The diary records eight-hour submissions on 6 September and the successful completion of the last run of part 14.2 on **12 October 2024**.

See [how the library reads a named checkpoint](original/search_library.cpp#L1294-L1344), [the timing breakdown](docs/run-history.md) and [the later two-process restart test](tests/restart.py).

## Which version is archived?

The 2024 run dates come from the research diary, particularly `Run_datas/meta.md`, lines 11–26 and 266–269. The last 2024 revision in this history is `390baaa2` (19 December). Its direct successor, `ed6e168d3bcb97c43d69059360d556c9514cb107` (15 January 2026), records extending the range of $m$ to $3^{S+1}$. The nine files under `original/` come from the latter snapshot, under `sum_product_tree`.

The [numerical notes](docs/numerics.md) compare the December and January code for the initial range and the spacing of descendants. The precise build used for each historical run remains unconfirmed. The local example exercises a single branch of the search.

Sampo Paukkonen
