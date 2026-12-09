# Performance

When does `fastmul!` beat `mul!`, by how much, and with which cut-off? Every number on this
page is the time of `fastmul!` divided by the time of `mul!` with the same element type and
the same BLAS library on the same machine (below 1 is faster). All of it comes from one
machine; other machines and BLAS libraries will have other cross-over points, so treat the
default cut-off as a starting point and measure on yours.

## Summary

On an Apple M1, square matrices:

| Element type, BLAS | Strassen–Winograd first beats `mul!` at | Best measured | Best cut-off |
|---|---|---|---|
| Float64, OpenBLAS, 1 thread | N = 1024 (0.94) | 0.69 at N = 8192 | 256–512 |
| Float32, OpenBLAS, 1 thread | N = 1024 (0.94) | 0.72 at N = 8192 | 512 |
| Float64, OpenBLAS, 4 threads | N = 3000 (0.96) | 0.80 at N = 8192 | 1024–2048 |
| Float32, OpenBLAS, 4 threads | N = 4096 (0.94) | 0.84 at N = 8192 | 2048 |
| Float64, Apple Accelerate | N = 4096 (0.93)¹ | 0.85 at N = 8192 | 1024 |
| Float32, Apple Accelerate | never up to N = 8192 (1.01 at best) | – | – |
| BigFloat (generic `mul!`) | N = 128 (0.97)² | see [BigFloat](@ref perf-bigfloat) | 64 |

¹ It is also 0.96 at N = 2048 but 1.01 at N = 3000: Accelerate's own speed varies with
the size (233–342 GFLOP/s here), which makes its cross-over ragged.
² Within the 3% treated here as noise; the clear gain at N = 256 is mostly from blocking,
not from the scheme (see below).

- **Strassen–Winograd is the best scheme throughout this range.** The ⟨4,4,4⟩:48 scheme
  `dps48(:accurate_261)` (one level, then Strassen–Winograd below it) catches up with it at
  N = 8192 but never passes it. Its rank-48 step saves more multiplications per level
  (48/64 against 49/64 for two Strassen levels), but it needs 319 block additions per
  level, with sharing, against 15.
- **Sharing common subexpressions pays.** Strassen–Winograd with sharing (15 additions per
  level) beats it without (24) by 2–5% everywhere it matters; for the 48 scheme the gain is
  larger (319 against 752 additions).
- **More BLAS threads move the cross-over up.** The leaf products run on all threads, but
  the block additions of the schemes do not (yet): with four threads they are 39% of the
  time of Strassen–Winograd at N = 4096, against 15% with one (see
  [Where the time goes](@ref perf-overhead)).
- **Accelerate is a harder baseline.** It runs Float32 at about 0.9–1.3 TFLOP/s on this
  machine, and no scheme beats it for Float32 in this range.

## Default cut-off

[`plan_fastmul`](@ref) splits a problem only while every block after the split has at
least `cutoff` rows and columns. From the sweeps below, the default for BLAS element types
is 512 with one BLAS thread and 256 per thread otherwise (1024 with four threads), read from
`BLAS.get_num_threads()` when the plan is built; for other element types it is 64. Only one
and four threads were measured, so the per-thread rule is an extrapolation beyond four.

## Setup

- Apple M1 (4 performance and 4 efficiency cores), 16 GB, macOS 27.2.1.
- Julia 1.13.3. OpenBLAS 0.3.30 (Julia's default), run with `BLAS.set_num_threads(1)` and
  with its default of 4 threads. Apple Accelerate through AppleAccelerate.jl 0.8.3, with
  its own threading.
- `A` and `B` are `N × N` with standard normal entries; `C` is preallocated and the plan is
  built before timing, so `fastmul!(C, A, B, plan)` allocates nothing and planning is not
  timed. Each configuration is timed as the minimum over at least 3 runs (2 above 5 s)
  after a warm-up run.
- Run-to-run variation: four fresh processes timing Float64 at N = 2048 on one thread gave
  spreads of 0.7% for `mul!` and 0.3% for Strassen–Winograd. Ratios below 0.97 are shown in
  bold as clear gains; anything between 0.97 and 1.03 is a tie.
- For each scheme the cut-offs 64, 128, …, 2048 were tried (4, 8, …, 64 for BigFloat); a
  cut-off that gives the same number of levels as a smaller one is the same plan and is not
  repeated. At N = 8192 with one thread only the most promising configurations were run.
- Raw results: `benchmark/results/apple-m1.csv` (machine description in `apple-m1.txt`). Reproduce with the commands at the end.

Each table gives, per scheme, the best ratio over the cut-offs tried, with the cut-off and
the number of levels in brackets. "48 + SW" is one level of `dps48(:accurate_261)` and then
Strassen–Winograd. Every column uses sharing except the last.

## OpenBLAS, one thread

### Float64

| N | `mul!` GFLOP/s | Strassen–Winograd | Strassen | 48 accurate_261 | 48 + SW | Strassen–Winograd, no sharing |
|---|---|---|---|---|---|---|
| 256 | 48.1 | 1.08 (128, 1) | 1.13 (128, 1) | 1.90 (64, 1) | 1.89 (64, 1) | 1.14 (128, 1) |
| 512 | 49.1 | 0.99 (256, 1) | 0.99 (256, 1) | 1.30 (64, 1) | 1.30 (128, 1) | 1.00 (256, 1) |
| 1024 | 48.6 | **0.94 (256, 2)** | 0.97 (512, 1) | 1.13 (128, 1) | 1.11 (256, 1) | 0.98 (512, 1) |
| 2048 | 48.2 | **0.87 (256, 3)** | **0.90 (512, 2)** | **0.96 (256, 1)** | **0.93 (256, 2)** | **0.91 (512, 2)** |
| 3000 | 48.5 | **0.85 (512, 2)** | **0.88 (512, 2)** | **0.89 (256, 1)** | **0.89 (512, 1)** | **0.88 (512, 2)** |
| 4096 | 48.4 | **0.78 (256, 4)** | **0.81 (512, 3)** | **0.85 (512, 1)** | **0.80 (256, 3)** | **0.83 (512, 3)** |
| 8192 | 47.9 | **0.69 (256, 5)** | – | **0.74 (256, 2)** | **0.69 (256, 4)** | – |

Strassen–Winograd with sharing, by cut-off:

| N | 64 | 128 | 256 | 512 | 1024 | 2048 |
|---|---|---|---|---|---|---|
| 512 | 1.31 | 1.06 | 0.99 | | | |
| 1024 | 1.24 | 1.01 | 0.94 | 0.95 | | |
| 2048 | 1.14 | 0.94 | 0.87 | 0.88 | 0.91 | |
| 3000 | 1.10 | 0.93 | 0.87 | 0.85 | 0.90 | |
| 4096 | 1.02 | 0.84 | 0.78 | 0.79 | 0.82 | 0.89 |
| 8192 | | | 0.69 | 0.69 | 0.72 | |

### Float32

| N | `mul!` GFLOP/s | Strassen–Winograd | Strassen | 48 accurate_261 | 48 + SW | Strassen–Winograd, no sharing |
|---|---|---|---|---|---|---|
| 256 | 93.7 | 1.13 (128, 1) | 1.21 (128, 1) | 2.44 (64, 1) | 2.43 (64, 1) | 1.24 (128, 1) |
| 512 | 96.7 | 1.00 (256, 1) | 1.04 (256, 1) | 1.47 (64, 1) | 1.47 (128, 1) | 1.05 (256, 1) |
| 1024 | 97.6 | **0.94 (512, 1)** | **0.95 (512, 1)** | 1.15 (128, 1) | 1.15 (256, 1) | **0.95 (512, 1)** |
| 2048 | 97.2 | **0.88 (512, 2)** | **0.90 (512, 2)** | 0.98 (256, 1) | 0.98 (512, 1) | **0.91 (512, 2)** |
| 3000 | 97.0 | **0.89 (512, 2)** | **0.91 (512, 2)** | **0.95 (256, 1)** | **0.95 (512, 1)** | **0.92 (512, 2)** |
| 4096 | 97.2 | **0.80 (512, 3)** | **0.82 (512, 3)** | **0.86 (512, 1)** | **0.82 (512, 2)** | **0.84 (512, 3)** |
| 8192 | 97.3 | **0.72 (512, 4)** | – | **0.80 (256, 2)** | **0.72 (512, 3)** | – |

## OpenBLAS, four threads

### Float64

| N | `mul!` GFLOP/s | Strassen–Winograd | Strassen | 48 accurate_261 | 48 + SW | Strassen–Winograd, no sharing |
|---|---|---|---|---|---|---|
| 256 | 169.5 | 1.58 (128, 1) | 1.78 (128, 1) | 6.82 (64, 1) | 6.82 (64, 1) | 1.83 (128, 1) |
| 512 | 179.1 | 1.21 (256, 1) | 1.30 (256, 1) | 2.80 (64, 1) | 2.81 (128, 1) | 1.32 (256, 1) |
| 1024 | 178.6 | 1.15 (512, 1) | 1.25 (512, 1) | 2.19 (128, 1) | 2.21 (256, 1) | 1.25 (512, 1) |
| 2048 | 158.8 | 1.02 (1024, 1) | 1.07 (1024, 1) | 1.41 (256, 1) | 1.41 (512, 1) | 1.05 (1024, 1) |
| 3000 | 146.7 | **0.96 (1024, 1)** | 0.97 (1024, 1) | 1.17 (256, 1) | 1.15 (512, 1) | 0.97 (1024, 1) |
| 4096 | 151.9 | **0.91 (1024, 2)** | **0.97 (2048, 1)** | 1.05 (512, 1) | 1.07 (1024, 1) | **0.95 (2048, 1)** |
| 8192 | 144.5 | **0.80 (2048, 2)** | **0.80 (2048, 2)** | **0.80 (1024, 1)** | **0.81 (1024, 2)** | **0.81 (2048, 2)** |

Strassen–Winograd with sharing, by cut-off:

| N | 64 | 128 | 256 | 512 | 1024 | 2048 |
|---|---|---|---|---|---|---|
| 1024 | 4.67 | 1.96 | 1.42 | 1.15 | | |
| 2048 | 3.80 | 1.73 | 1.30 | 1.11 | 1.02 | |
| 3000 | 2.57 | 1.57 | 1.20 | 1.01 | 0.96 | |
| 4096 | 3.26 | 1.51 | 1.15 | 0.99 | 0.91 | 0.92 |
| 8192 | 2.74 | 1.31 | 1.06 | 0.89 | 0.80 | 0.80 |

### Float32

| N | `mul!` GFLOP/s | Strassen–Winograd | Strassen | 48 accurate_261 | 48 + SW | Strassen–Winograd, no sharing |
|---|---|---|---|---|---|---|
| 256 | 335.8 | 1.87 (128, 1) | 2.18 (128, 1) | 8.75 (64, 1) | 8.90 (64, 1) | 2.29 (128, 1) |
| 512 | 359.0 | 1.32 (256, 1) | 1.45 (256, 1) | 3.60 (64, 1) | 3.56 (128, 1) | 1.50 (256, 1) |
| 1024 | 362.2 | 1.11 (512, 1) | 1.19 (512, 1) | 2.24 (128, 1) | 2.24 (256, 1) | 1.17 (512, 1) |
| 2048 | 340.6 | 1.03 (1024, 1) | 1.09 (1024, 1) | 1.53 (256, 1) | 1.53 (512, 1) | 1.08 (1024, 1) |
| 3000 | 317.2 | 0.99 (1024, 1) | 1.02 (1024, 1) | 1.32 (256, 1) | 1.31 (512, 1) | 1.02 (1024, 1) |
| 4096 | 320.2 | **0.94 (2048, 1)** | 0.98 (2048, 1) | 1.11 (512, 1) | 1.16 (1024, 1) | 0.97 (2048, 1) |
| 8192 | 294.8 | **0.84 (2048, 2)** | **0.84 (2048, 2)** | **0.86 (1024, 1)** | **0.86 (2048, 1)** | **0.85 (2048, 2)** |

## Apple Accelerate

### Float64

| N | `mul!` GFLOP/s | Strassen–Winograd | Strassen | 48 accurate_261 | 48 + SW | Strassen–Winograd, no sharing |
|---|---|---|---|---|---|---|
| 256 | 341.7 | 2.28 (128, 1) | 2.70 (128, 1) | 9.63 (64, 1) | 9.64 (64, 1) | 2.83 (128, 1) |
| 512 | 259.1 | 1.20 (256, 1) | 1.27 (256, 1) | 3.39 (64, 1) | 3.37 (128, 1) | 1.35 (256, 1) |
| 1024 | 290.8 | 1.50 (512, 1) | 1.57 (512, 1) | 2.76 (128, 1) | 2.76 (256, 1) | 1.67 (512, 1) |
| 2048 | 241.2 | **0.96 (1024, 1)** | 0.99 (1024, 1) | 1.67 (256, 1) | 1.67 (512, 1) | 1.02 (1024, 1) |
| 3000 | 268.6 | 1.01 (1024, 1) | 1.04 (1024, 1) | 1.55 (256, 1) | 1.55 (512, 1) | 1.05 (1024, 1) |
| 4096 | 235.3 | **0.93 (1024, 2)** | **0.95 (2048, 1)** | 1.06 (512, 1) | 1.07 (1024, 1) | **0.95 (2048, 1)** |
| 8192 | 233.6 | **0.85 (1024, 3)** | **0.87 (2048, 2)** | **0.91 (1024, 1)** | **0.90 (1024, 2)** | **0.88 (2048, 2)** |

### Float32

| N | `mul!` GFLOP/s | Strassen–Winograd | Strassen | 48 accurate_261 | 48 + SW | Strassen–Winograd, no sharing |
|---|---|---|---|---|---|---|
| 256 | 1268.2 | 4.38 (128, 1) | 5.66 (128, 1) | 27.28 (64, 1) | 27.27 (64, 1) | 6.03 (128, 1) |
| 512 | 1348.1 | 2.40 (256, 1) | 2.86 (256, 1) | 11.04 (64, 1) | 11.06 (128, 1) | 3.04 (256, 1) |
| 1024 | 1006.8 | 1.40 (512, 1) | 1.48 (512, 1) | 4.37 (128, 1) | 4.37 (256, 1) | 1.54 (512, 1) |
| 2048 | 947.5 | 1.50 (1024, 1) | 1.51 (1024, 1) | 2.75 (256, 1) | 2.74 (512, 1) | 1.61 (1024, 1) |
| 3000 | 975.2 | 1.15 (1024, 1) | 1.24 (1024, 1) | 2.47 (256, 1) | 2.42 (512, 1) | 1.25 (1024, 1) |
| 4096 | 895.2 | 1.04 (2048, 1) | 1.07 (2048, 1) | 1.74 (512, 1) | 1.74 (1024, 1) | 1.09 (2048, 1) |
| 8192 | 906.6 | 1.01 (2048, 2) | 1.07 (2048, 2) | 1.18 (1024, 1) | 1.19 (2048, 1) | 1.10 (2048, 2) |

## [BigFloat](@id perf-bigfloat)

`BigFloat` (256-bit precision) has no BLAS, so the leaves use Julia's generic `mul!`, and
every arithmetic operation allocates. Timings depend on the state of the heap: inside one
long-running process, `mul!` at N = 256 took 3.4 s, against 1.2 s on its first call in a
fresh process, even with `GC.gc()` before every run. So each configuration below was timed
in its own process (`benchmark/bigfloat.jl`), with `GC.gc()` before every run.

Even so, generic `mul!` slows from 24 to 10 MFLOP/s between N = 128 and N = 256, and any
blocking at all avoids that. The **control** column separates the two effects: it runs the
classical ⟨2,2,2⟩ scheme (8 products, no saving) through the same driver, so it has the same
blocks as Strassen–Winograd and no fast arithmetic.

| N | `mul!` MFLOP/s | Strassen–Winograd | Strassen | 48 accurate_261 | classical ⟨2,2,2⟩ (control) | Strassen–Winograd, no sharing |
|---|---|---|---|---|---|---|
| 64 | 24.6 | 1.02 (32, 1) | 1.03 (32, 1) | 1.37 (16, 1) | 1.08 (32, 1) | 1.06 (32, 1) |
| 128 | 24.0 | 0.97 (64, 1) | 0.99 (64, 1) | 1.14 (16, 1) | 1.07 (64, 1) | 1.04 (64, 1) |
| 256 | 10.4 | **0.38 (64, 2)** | **0.40 (64, 2)** | **0.42 (32, 1)** | **0.47 (64, 2)** | **0.41 (64, 2)** |

Against the control, Strassen–Winograd takes 0.38 / 0.47 ≈ 0.81 of the time at N = 256
with two levels, close to the 49/64 ≈ 0.77 of the multiplications it keeps. That, not the
0.38 against plain `mul!`, is the fair measure of what the scheme saves; the rest is
`mul!`'s own slowdown on large generic matrices.

## [Where the time goes](@id perf-overhead)

`benchmark/overhead.jl` splits the time of `fastmul!` at N = 4096 (Float64, OpenBLAS) into
the leaf products (timed with `mul!` on blocks of the leaf size, times the number of
leaves) and the rest, which is the block additions. It bounds the interpreter's own cost
by timing the programs on 1 × 1 blocks.

| Scheme, cut-off, levels | BLAS threads | Total | Leaf products | Additions | Interpreter (upper bound) |
|---|---|---|---|---|---|
| Strassen–Winograd, 512, 3 | 1 | 2.24 s | 85% | 15% | 0.002% |
| 48 accurate_261, 256, 2 | 1 | 2.63 s | 62% | 38% | 0.012% |
| Strassen–Winograd, 512, 3 | 4 | 0.84 s | 61% | 39% | 0.004% |
| 48 accurate_261, 256, 2 | 4 | 1.65 s | 28% | 72% | 0.021% |

- The interpreter costs nothing measurable (under 30 ns per block operation), so the
  program-interpreter design stays (no generated code).
- The additions are memory-bound passes over whole blocks, and they run on one thread.
  With four BLAS threads the leaf products get four times faster but the additions do
  not, which is why the cross-over moves up and the 48 scheme, with its many additions,
  falls behind. Multithreaded block additions are the obvious next improvement.

## Reproducing

```bash
julia --project=benchmark benchmark/performance.jl --threads=1          # OpenBLAS, 1 thread
julia --project=benchmark benchmark/performance.jl --threads=default    # OpenBLAS, default threads
julia --project=benchmark benchmark/performance.jl --accelerate --threads=default   # macOS
julia --project=benchmark benchmark/performance.jl --mkl --threads=default          # x86-64
julia --project=benchmark benchmark/bigfloat.jl                         # BigFloat, one process per case
julia --project=benchmark benchmark/overhead.jl [--threads=default]
julia --project=benchmark benchmark/report.jl                           # tables from the CSVs
```

Results go to `benchmark/results/<cpu>.csv`, one file per machine (`<cpu>` is Julia's
`Sys.CPU_NAME`), with a `<cpu>.txt` describing the machine.

The single-thread and four-thread runs take 30 to 50 minutes each on this machine, most
of it at N = 8192.
