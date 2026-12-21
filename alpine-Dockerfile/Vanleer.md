# Van Leer splitting solver (`test.c`): glibc vs musl performance

## Summary

The same source code, built with the same compiler and flags, runs **2.9× slower with glibc** than with glibc plus one allocator setting (and 2.3× slower than with musl).

The cause is **where the 37 arrays are placed in memory**, not the amount of work:

- Each array is 16,000,000 B, larger than glibc's default mmap threshold (128 KB), so glibc's allocator (`posix_memalign`) gets each one from a separate `mmap`. Every array therefore starts at the same offset inside its 4 KB page.
- When a loop stores to one array and then loads from another, the CPU compares only the low 12 bits of the addresses (address mod 4096) against stores that are still pending. With all arrays at the same offset these bits match, so the load is held back even though the addresses are different. This is called **4K aliasing**.

Moving the arrays to the heap with `GLIBC_TUNABLES=glibc.malloc.mmap_threshold=33554432` staggers their start addresses. Nothing else changes: same binary, same number of loads, same memory footprint. The aliasing events drop by a factor of about 600 and the run time drops from 114 s to 40 s.

## Test setup

| Item | Value |
|---|---|
| CPU | Intel Core i3-14100 (4 P-cores, AVX2, no AVX-512), single thread |
| Libraries | glibc (system), musl 1.2.4 via `musl-gcc` |
| Build flags | `-O3 -march=native -ffast-math` (see `makefile`) |
| Problem | 2D dam break, 2000 × 2000 cells, `TOTAL_TIME = 1.0` s, fixed DT → **800 steps** |
| Work unit | 2000 × 2000 × 800 = 3.2 × 10⁹ cell-steps |
| What is timed | the whole program, including writing `results.dat` (4 M lines with `fprintf`) |

The `Dockerfile` in this folder is not used. All runs are native on the host.

## How to reproduce

### Prerequisites

```bash
sudo apt install build-essential musl-tools linux-tools-common linux-tools-$(uname -r)
# If perf refuses to count events as a normal user:
sudo sysctl kernel.perf_event_paranoid=1
```

### Commands

```bash
cd alpine-Dockerfile/Vanleer
make                  # builds main (glibc) and main_musl (musl)

TUN="GLIBC_TUNABLES=glibc.malloc.mmap_threshold=33554432"
EV=cpu_core/ld_blocks.address_alias/,cpu_core/mem_inst_retired.all_loads/,cpu_core/cycles/

# 1. Time and hardware counters (one run each)
perf stat -e $EV ./main      > /dev/null
perf stat -e $EV ./main_musl > /dev/null
env $TUN perf stat -e $EV ./main > /dev/null

# 2. Which function the time goes to
perf record -e cpu_core/cycles/u -o glibc.data ./main      > /dev/null
perf record -e cpu_core/cycles/u -o musl.data  ./main_musl > /dev/null
perf report -i glibc.data --stdio --sort symbol > report_glibc.txt
perf report -i musl.data  --stdio --sort symbol > report_musl.txt

# 3. Which function and which instructions the 4K aliasing happens in
perf record -e cpu_core/ld_blocks.address_alias/ -o alias_glibc.data ./main > /dev/null
perf record -e cpu_core/ld_blocks.address_alias/ -o alias_musl.data ./main_musl > /dev/null
env $TUN perf record -e cpu_core/ld_blocks.address_alias/ -o alias_tunable.data ./main > /dev/null
perf report -i alias_glibc.data   --stdio --sort symbol > report_alias_glibc.txt
perf report -i alias_musl.data    --stdio --sort symbol > report_alias_musl.txt
perf report -i alias_tunable.data --stdio --sort symbol > report_alias_tunable.txt
perf annotate -i alias_glibc.data --stdio Update_U_from_F > annotate_alias_glibc.txt

# 4. Memory use (run in a second terminal while the program is running)
ps -o pid,vsz,rss,comm -C main
ps -o pid,vsz,rss,comm -C main_musl

# 5. Page offset of every array (the program prints 37 lines and exits; no simulation)
#    First set NX and NY in test.c (lines 19-20), and set N below to the same value.
N=170
gcc      -O3 -march=native -ffast-math -DSHOW_OFFSETS test.c -o main_offsets      -lm
musl-gcc -O3 -march=native -ffast-math -DSHOW_OFFSETS test.c -o main_musl_offsets -lm
./main_offsets          > offsets_glibc_$N.txt
env $TUN ./main_offsets > offsets_tunable_$N.txt
./main_musl_offsets     > offsets_musl_$N.txt
python3 plot_offsets.py page_offsets_$N.png \
    "${N}x$N, glibc (default)=offsets_glibc_$N.txt" \
    "${N}x$N, glibc + tunable=offsets_tunable_$N.txt" \
    "${N}x$N, musl=offsets_musl_$N.txt"
```

`TUN` must be set in the same terminal before the `env $TUN` lines. If it is empty, those lines silently run the default glibc configuration.

On a CPU without a hybrid PMU (older Intel), drop the `cpu_core/…/` wrapper and use `ld_blocks.address_alias`, `mem_inst_retired.all_loads`, `cycles`. AMD CPUs do not have the `ld_blocks.address_alias` event.

## Expected results (i3-14100, one run each)

### Table 1. `perf stat` counters

| | glibc (default) | musl | glibc + tunable |
|---|---|---|---|
| Elapsed time | 114.4 s | 50.8 s | 39.6 s |
| Slower than glibc + tunable | 2.89× | 1.28× | 1.00× |
| `ld_blocks.address_alias` | 3,688,089,115 | 650,507,990 | 5,975,184 |
| **4K aliasing per cell-step** | **1.15** | **0.20** | **0.0019** |
| Alias events ÷ loads | 2.89% | 0.52% | 0.005% |
| `mem_inst_retired.all_loads` | 127,556,339,994 | 125,678,965,177 | 127,347,469,117 |
| Loads per cell-step | 39.9 | 39.3 | 39.8 |
| Cycles per cell-step | 164 | 73 | 58 |
| Clock (cycles ÷ user time) | 4.60 GHz | 4.66 GHz | 4.69 GHz |

### Table 2. Where the cycles go (`report_glibc.txt`, `report_musl.txt`)

The percentages in a perf report are relative to that run's own total. To compare two runs, multiply each percentage by the run's `Event count`:

| Function | glibc (10⁹ cycles) | musl (10⁹ cycles) | glibc ÷ musl |
|---|---|---|---|
| `Update_U_from_F` | 433.3 | 130.6 | **3.32×** |
| `Compute_F_from_P` | 75.9 | 61.6 | 1.23× |
| `Compute_P_from_U` | 12.9 | 12.8 | 1.01× |
| everything else (mostly `Save_Results` / `fprintf`) | 7.9 | 24.9 | 0.32× |
| total | 530.0 | 229.9 | 2.31× |

### Table 3. Where the 4K aliasing happens (`report_alias_glibc.txt`, `report_alias_musl.txt`, `report_alias_tunable.txt`)

Aliasing events per function (percentage × `Event count`):

| Function | glibc | musl | glibc + tunable |
|---|---|---|---|
| `Update_U_from_F` | **2,646 M** (71.0%) | 23 M (3.7%) | 1.6 M |
| `Compute_F_from_P` | 1,076 M (28.9%) | 597 M (95.8%) | 2.5 M |
| everything else | 4 M | 4 M | 3 M |
| total | 3,726 M | 624 M | 6.9 M |

The tunable run has only 69 samples, so its split between functions is rough. Its total is what matters.

### Table 4. Which instructions (`annotate_alias_glibc.txt`, glibc, inside `Update_U_from_F`)

89% of the aliasing samples in `Update_U_from_F` fall on three instructions in loop 1 (the scalar loop that fills the boundary-flux arrays). This event is not precise, so perf charges each sample to the instruction right after the load that was blocked:

| Sample address | Share of samples | Load just before it |
|---|---|---|
| `0x2082` | 50.9% | `vmovss -0x4(%r12,%rax)`, r12 = `hp0` → `hp0[index-1]` |
| `0x208e` | 6.9% | same pattern → `hp1[index-1]` |
| `0x209a` | 30.8% | same pattern → `hp2[index-1]` |

These are the loads in `Bottom_f*[index] = hp*[index-1]`. The previous iteration of the same loop has just stored to `Left_f*`, `Right_f*`, `Bottom_f*` and `Top_f*` at that same index, and those stores are still in the store buffer. Under glibc every array has the same address mod 4096, so `hp*[index-1]` matches those pending stores in the low 12 bits and the load is held back. The loads of `hm*[index+1]` in the same loop are not hot: they point one cell ahead, where no store is pending yet.

### Table 5. Memory use (RSS from `ps` while running, see `result-figure/PID-memory.png`)

| | glibc (default) | musl | glibc + tunable |
|---|---|---|---|
| RSS | 579,464 KB | 578,708 KB | 579,352 KB |

All three are about 37 × 16,000,000 B ≈ 578,000 KB. The tunable changes where the arrays are, not how much memory is used.

## Array size and the mmap threshold

glibc's `malloc` gives every allocation of 128 KB (131,072 B) or more its own `mmap`, and every
`mmap` starts at the same page offset. Each array here is `NX × NY × 4` bytes, so:

- 170 × 170 = 115,600 B, below the threshold (arrays are on the heap);
- 200 × 200 = 160,000 B, above the threshold (each array is its own `mmap`).

Nothing else changes between the two sizes. `TOTAL_TIME = 500`, so 170 × 170 runs 33,993 steps
and 200 × 200 runs 39,985 steps.

### Table 6. `perf stat` counters below and above the threshold

| | 170² glibc | 170² musl | 170² glibc + tunable | 200² glibc | 200² musl | 200² glibc + tunable |
|---|---|---|---|---|---|---|
| Array size vs threshold | below | below | below | above | above | above |
| Elapsed time | 9.19 s | 10.90 s | 9.31 s | 51.27 s | 17.08 s | 12.48 s |
| Slower than glibc + tunable | 0.99× | 1.17× | 1.00× | **4.11×** | 1.37× | 1.00× |
| `ld_blocks.address_alias` | 3,371,719 | 114,212,845 | 3,843,289 | 2,078,215,997 | 661,653,484 | 2,085,581 |
| **4K aliasing per cell-step** | **0.0034** | **0.12** | **0.0039** | **1.30** | **0.41** | **0.0013** |
| Loads per cell-step | 37.5 | 37.4 | 37.5 | 37.5 | 37.4 | 37.4 |
| Cycles per cell-step | 43.7 | 51.9 | 44.3 | 149.7 | 49.9 | 36.5 |

Loads per cell-step = mem_inst_retired.all_loads ÷ (NX × NY × steps)\
Cycles per cell-step = Cycle ÷ (NX x NY x steps)\

How to read it:

- Loads per cell-step are the same in all six runs, so every run does the same work. The
  difference in cycles comes from how long the loads wait.
- glibc below the threshold has the same aliasing and speed as glibc + tunable. Above the
  threshold, aliasing per cell-step rises about 380 times (0.0034 → 1.30) and the run becomes
  4.11 times slower than glibc + tunable.
- The tunable changes nothing at 170² because the arrays are already on the heap. At 200² it
  moves them to the heap and the aliasing disappears. The threshold therefore acts like a switch:
  it decides whether the arrays share one page offset, and that decides the aliasing.
- musl stays at about 50 cycles per cell-step on both sides of the threshold. At 170² it is the
  slowest of the three because of its aliasing in `Compute_F_from_P` (see Table 7).
- Open question: musl's aliasing is 3.6 times higher at 200² than at 170², although the
  arrays used in `Compute_F_from_P` have the same page offsets at both sizes (Table 7). This is
  not explained yet.

### Table 7. Page offset of each array (`offsets_*.txt`, `page_offsets_*.png`)

| | 170² (below threshold) | 200² (above threshold) |
|---|---|---|
| glibc (default) | 64, 992, 1920, … (+928 B each); 37 distinct | all 37 arrays at 64 |
| glibc + tunable | same as default (64, 992, 1920, …); 37 distinct | 64, 384, 704, 1024, … (+320 B each); 37 distinct |
| musl | 32, 64, 64, 96, 96, …, 544, 512, 512, 480; 17 distinct | 32, 64, 64, 96, 96, …, 576, 576, 608, 608; 19 distinct |

How to read it:

- Page offset = address mod 4096. The CPU checks a load against pending stores with only
  these 12 bits. Addresses change from run to run because of ASLR, but ASLR moves memory by whole
  pages, so the page offset is the same in every run.
- glibc at 200²: every array starts at 64, so a load from one array and a store to another at
  the same index match in all 12 bits. This gives the 1.30 alias events per cell-step in Table 6.
- glibc at 170²: on the heap, each array starts 115,616 B after the previous one, which is
  928 B further into the page. That is wider than the store buffer can cover, so almost no
  aliasing.
- musl: every allocation gets a small offset that grows by 32 B every two arrays. The arrays
  that `Compute_F_from_P` reads (p, u: 32–128 B) and writes (f, fp, fm, h, hp, hm: 128–416 B)
  are only 0–96 B apart, close enough to alias. This is why musl's aliasing is in
  `Compute_F_from_P`.
- musl at 170²: the last five arrays share one larger block with 131,072 B slots (32 pages), so
  their offsets go back to 544–480. At 200² every array is its own `mmap` and the offsets keep
  rising to 608.

## Which statistics explain the difference

The argument rests on six observations. Read them in this order.

1. **The work is the same.** The number of loads per cell-step is 39.9 / 39.3 / 39.8 (Table 1). The binaries execute the same loop code, so the time difference is not caused by doing more work.
2. **The extra time is in one function.** In absolute cycles (Table 2), `Update_U_from_F` is 3.3× slower under glibc, while `Compute_P_from_U` is identical. `Update_U_from_F` contains the only loop that is still scalar: it fills the Left/Right/Bottom/Top arrays and touches many arrays per cell. This is the loop where a memory-layout effect is expected to matter most.
3. **The CPU counts the specific stall.** `ld_blocks.address_alias` counts loads that were blocked by 4K aliasing. It falls from 1.15 to 0.20 to 0.0019 per cell-step, in the same order as the run times (Table 1).
4. **The stalls happen in the slow function.** Sampling on this event (Table 3) puts 71% of glibc's aliasing in `Update_U_from_F`, the function that has the extra time. Under musl, aliasing in that function drops 116× (2,646 M → 23 M) and its cycles drop 3.3× (Table 2).
5. **The stalled instructions match the mechanism.** Inside `Update_U_from_F`, 89% of the samples are on three loads, `hp*[index-1]`, which read an index the loop has just stored to in other arrays (Table 4). Loads that look forward (`hm*[index+1]`) are not affected. This is the pattern 4K aliasing predicts.
6. **Changing only the placement removes the problem.** `GLIBC_TUNABLES` changes nothing but the allocator's choice between `mmap` and the heap. Same binary, same loads (Table 1), same RSS (Table 5). Aliasing drops by about 600× and time drops 2.9×. This is the controlled experiment that turns the correlations in points 3–5 into a cause.

Why the alias count ratio (5.7×, glibc vs musl) is larger than the time ratio (2.3×): a blocked load only delays that load. The out-of-order core keeps doing other work, so not every event costs the same amount of time.
