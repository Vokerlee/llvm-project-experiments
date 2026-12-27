# Rectangular FMA scheduling for the allocation experiment

The X86 scheduler flag `-x86-order-fma-broadcasts` enables an experimental
DAG mutation in the pre-allocation scheduler on 64-bit X86. It defaults
to off. Use `-x86-report-fma-broadcasts` with it to report rows, vector
columns, the two predicted peaks and the number of ordering requests.

The supported region contains one memory broadcast per row, one aligned
YMM load per vector column, and a distinct three-register FMA update for
each pair. An outer product with R rows and C vector columns has R C
accumulators. With all broadcasts live and a single loaded column, its
local pressure is R C + R + 1. Keeping the C loaded columns and finishing
one broadcast at a time gives R C + C + 1. Only consider multi-column
regions where the former exceeds 16 and the latter does not. This screen
compares two orientations. It does not measure total register pressure,
predict native ordering, or promise a spill-free allocation.

The mutation orders all FMA consumers of one broadcast before the next
broadcast. Check the proposed ordering against existing dependencies
first. Do not remove instructions or dependency edges. Neither arithmetic
order within a reduction nor the normal register allocator is replaced.
Test both PBQP and Greedy, inspect the generated inner loop, validate
the output and measure compiled kernels. This is separate from the
[post-solve register exchanges](PBQPRepair.md).

```sh
llc -O3 -mcpu=haswell -enable-new-pm=false -verify-machineinstrs \
    -regalloc=pbqp -x86-order-fma-broadcasts -x86-report-fma-broadcasts \
    kernel.ll -o scheduled.s
```
