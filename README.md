# A Fourier search that could resume between cluster jobs

**Sampo Paukkonen · University of Helsinki · C++20, OpenMP, GMP, MPFR and Slurm**

In September 2024 I split a checkpoint containing 61,450,339 pending inputs into three parts. The two large parts each had 389 batches. One logged 86 hours of computation across 11 runs. The other logged 484 hours across 19. I had to fit the work into individual jobs with time limits as short as eight hours.

We wanted to know whether numerical estimates for a maximal function $Q(k)$ could tell us where to start an induction argument for Fourier decay. Each candidate the search retained could generate nine more inputs. I needed a way to save the pending work, divide it between shorter jobs and check that each job resumed where it should.

I developed the original C++ library in 2024 and managed the computations on the University of Helsinki’s Ukko supercomputer cluster. This repository contains selected original source files, contemporary development records and a subsequently prepared reproducible demonstration. Further details on authorship and development are available in [HISTORY.md](HISTORY.md).

[May 2024 debugging note](records/may-tree.txt#L75-L113) · [Archived C++ library](original/search_library.cpp) · [Block 14 and its logs](docs/run-history.md) · [Source history and limitations](docs/provenance.md)

## Try a restart locally

The demonstration follows a single input from the University of Helsinki’s Ukko cluster. It uses a temporary directory, runs on a laptop and needs no cluster account. The commands below target Linux with CMake 3.20 or newer. For Debian or Ubuntu, install the development packages if needed.

```sh
sudo apt install build-essential cmake libgmp-dev libmpfr-dev libmpfrc++-dev python3
```

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
python3 tests/restart.py build/fourier_demo
```

The first process gets a simulated remaining budget of 24 minutes. The original loop immediately saves its pending queue and stops. A second process reads the checkpoint, checks all nine descendants and finishes with an empty queue. The test verifies both saved files and both process logs.

```text
Process 1 saved one S = 48 input and exited before processing it.
Process 2 read the saved input and finished with zero pending inputs.
```

Run the numerical example and the complete test suite with

```sh
./build/fourier_demo
ctest --test-dir build --output-on-failure
```

The example uses up to four OpenMP threads. Set `OMP_NUM_THREADS=1` to run serially. With `-DBUILD_TESTING=OFF` you can build the C++ example without Python.

## Replay a 2024 debugging check

In May I checked a small tree by hand. My first output had six entries and ended one level too soon. The [working note](records/may-tree.txt#L75-L113) preserves the output before and after the change. To reproduce the two tables with my original binary-tree routines, run

```sh
ctest --test-dir build -R may_trace -V
```

The [new test harness](tests/history.cpp) checks the complex and real results of all 16 entries at the printed precision. The [May patch](records/may-main.diff) also shows the stack and map I used for the larger computations.

## Where the time went

At each step I divided the frequency by either 2 or 3. Dividing by 2 then 3 leads to the same frequency as doing it in the reverse order. The paths collect different factors along the way, but the rest of the computation can be shared. For a single input, the $2^{48}$ paths of length 48 visit just 1,225 distinct states across all levels of the tree.

The difficult part was deciding how to handle the growing list of inputs. I used OpenMP within each job and submitted independent jobs through Slurm. I saved the queue in batches so that I could divide the remaining work when shorter allocations were available.

![Iteration hours by depth. Part 14.2 spent 201.53 hours at depth 46 alone.](docs/block-14.svg)

These are sums of logged iteration times over multiple jobs. They exclude queueing, checkpoint writes and jobs filed as failed. See the [per-depth data](docs/block-14.csv) and [accounting notes](docs/run-history.md).

## Three things to inspect

| Question | Code and evidence |
| --- | --- |
| How can different paths reuse a result? | [The evaluator](src/search_library.cpp) uses an explicit stack and a map of completed states. [The example](examples/demo.cpp) checks it against all eight paths at depth three. |
| Can the computation resume? | [The checkpoint test](tests/restart.py) runs two separate processes. [An original driver](original/block_search_14_2.cpp) gives the checkpoint and maximum files for one of the three parts. |
| What goes wrong with native integers? | [The overflow test](tests/check_overflow.py) runs two unmodified diagnostic programs. A single intermediate multiplication already exceeds 64 bits before the remainder is taken. |

## Authorship and scope

The mathematics is joint work with Tuomas Sahlsten and Lauritz Streck. Lauritz suggested an optimisation I worked on in June. The [2024 records](records/) preserve selected changes from May and August. The [nine archived files](original/) are unchanged copies from the 15 January 2026 revision, which includes a later change to the range of $m$. The [runnable selection](src/), build files, examples, tests and documentation were prepared later with AI assistance.

The example verifies individual values and restart behaviour. The [numerical notes](docs/numerics.md) explain why the December 2024 and January 2026 searches consider different candidates. This release makes no claim of an exhaustive computation of $Q(k)$.
