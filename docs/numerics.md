# What the numbers mean

## From a complex factor to a scalar bound

In the uniform 2–3 system, averaging over shifts 0 and 1 gives the complex mask $(1+e^{2\pi i y})/2$, up to Fourier sign convention. Its magnitude is $|\cos(\pi y)|$. The early code tracked a complex average alongside the average of products of magnitudes. The latter bounds the magnitude of the former by the triangle inequality. The search uses that scalar control quantity, so it can work directly with real numbers.

The starting frequency is $m2^S/3$. After $l$ divisions by two and $r$ by three, the local weight is

$$
g_{l,r}=\left|\cos\left(\pi\frac{m2^{S-l}}{3^{r+1}}\right)\right|.
$$

At $l+r=S$ the evaluator returns the local weight. At each earlier state it multiplies the weight by the sum of its two child results. It multiplies the final sum by $2^{-S}$. There are $S$ divisions and $S+1$ factors, including the root and leaves.

| Local example | Computed value, rounded |
| --- | ---: |
| Depth 3, index 1 | 0.110452373305 |
| Depth 48, index 24656612409362292590186 | 0.000101705540174 |
| Largest of its nine descendants at depth 50 in this demo | 0.0000744287742675 |

The depth-48 value is above the threshold 0.0001. All nine children fall below it, so this one branch stops. No conclusion about other branches follows.

## Reading the May 2024 working note

The [working note](../records/may-tree.txt#L75-L113) prints a complex sum and a separate positive sum labelled `abs`. The latter sums the magnitudes of path products. Taking the magnitude after summing the complex products generally gives a different number.

The [replay](../tests/history.cpp) uses the note’s unhalved factors, with its root set to $1+0i$ as recorded. This root convention fixes a common phase and preserves its magnitude. The binary routine divides by $4^d$ for a subtree of depth $d$. The test reverses that division to compare with the raw tables. It checks the program output, which differs slightly from the hand calculation made with rounded inputs.

At depth three, each path has four factors and the eight paths are equally likely. To get the later scalar control value, divide the unrounded positive sum by $2^4$ to halve each factor and by $2^3$ to average the paths. The raw sum is approximately 14.137903783. Dividing by 128 gives 0.110452373305 to twelve decimal places. The test also checks the result against the later MPFR evaluator. The historical binary routine is only used for these tiny trees.

## Where 64 bits run out

The two [native](../original/MPFR_original_comparison.cpp) and [extended](../original/MPFR_test.cpp) diagnostic programmes use $S=63$ and $m=2^{62}$. At $(l,r)=(0,20)$ the modulus is $3^{21}$. The residues of the operands both fit into 64 bits. Their product, 31,819,355,649,154,046,039, exceeds the largest unsigned 64-bit integer, 18,446,744,073,709,551,615.

| Arithmetic | Remainder | Printed weight |
| --- | ---: | ---: |
| Native unsigned 64-bit product | 4,226,537,680 | 0.296882 |
| Exact GMP integer product | 2,383,929,563 | 0.754455 |

The integer product must be correct before MPFR evaluates the trigonometric functions. Run the two original programmes and a separate calculation with exact integer residues using

```sh
ctest --test-dir build -R integer_overflow -V
```

In this stress test 944 of 2,080 native outputs differ and all 2,080 extended outputs match the independent calculation at the printed precision. This is a deliberately difficult test input. It does not establish how often such errors occurred in any research run.

## What changed between December 2024 and January 2026

The December source at `390baaa2` and the archived January source at `ed6e168d` use the same local weights and the same recurrence for a fixed pair $(S,m)$. The search changed which pairs it visits. For $S\ge 1$ within the intended native integer range, the threshold generator scans positive indices $m<P$ with $3\nmid m$.

| Operation | 19 December 2024 | 15 January 2026 |
| --- | ---: | ---: |
| [Upper limit $P$ of the initial scan](../original/search_library.cpp#L250-L266) | $3^S$ | $3^{S+1}$ |
| [Modulus $P$ for division by four](../original/search_library.cpp#L511-L533) | $3^S$ | $3^{S+1}$ |
| [Spacing $P$ of the nine descendants](../original/search_library.cpp#L538-L555) | $3^S$ | $3^{S+1}$ |

The [queue loop](../original/search_library.cpp#L1049-L1067) calls both descendant routines. For an input $0<m<P$ they find $0\le x_0<P$ with $4x_0\equiv m\pmod P$ and test $x_0+jP$ for $j=0,\ldots,8$ at depth $S+2$. The demo follows January. The separate `max_frequency_finder` still uses $3^S$ in January. Also, [starting a numbered block](../original/search_library.cpp#L1239-L1255) reads a precomputed CSV, so the generator alone cannot establish what those files contained.

### A small example where the range matters

At $S=2$ the two ranges contain six and eighteen eligible indices respectively. Using the same evaluator on both gives the following results.

| Range | Maximum | Indices exceeding 0.25 |
| --- | ---: | --- |
| $1\le m<9$ | 0.245673026764 | None |
| $1\le m<27$ | 0.273136029600 | 13 and 14 |

Run `ctest --test-dir build -R initial_ranges -V` to check the example. The cutoff here is illustrative. The cluster search used 0.0001.

The denominator in the weight $g_{l,r}$ can reach $3^{S+1}$. Shifting $m$ by $3^{S+1}$ adds an integer to every phase, so the control value is periodic with that period. Shifting by $3^S$ leaves all factors unchanged **except possibly the leaf reached by dividing by three at every step**. That is one path of probability $2^{-S}$. For $3\nmid m$ the shared root factor is $1/2$, so the absolute change from this shorter shift is at most $2^{-(S+1)}$ for $S\ge1$. This bound concerns one pair of evaluations. A small difference can change whether a candidate passes a threshold.

### What the job logs can establish

The 2024 logs support the December spacing. Suppose a job had $n$ parents. The code arranges the candidates in nine consecutive groups of $n$ and slices that list into batches of up to a million. Since $0\le x_0<P$, a reported index $y$ belongs to group $\lfloor y/P\rfloor$. The job log records its batch, which restricts the possible groups.

For example, at depth 34 a block 10 iteration had 119,977 parents and 1,079,793 children. Only group 8 could appear in the second batch. The reported maximiser there was 134875985884951075. Dividing by $3^{34}$ gives integer part 8. Dividing by $3^{35}$ gives 2.

Assuming the surviving batch order, all 106,712 recorded terminal batch maxima are compatible with $3^S$. Of those reports, 47,733 conflict with $3^{S+1}$. These counts come from a separate analysis of the private logs. They indicate a version difference. They do not determine the domain of the initial scan or establish that a search was exhaustive. At the example depth-48 input the two conventions even give the same printed maximum to six significant digits while selecting different indices.
