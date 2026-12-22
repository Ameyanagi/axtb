# Vendored, patched crates

| crate | version | upstream | license | patch |
|---|---|---|---|---|
| gemm-common | 0.18.2 | https://github.com/sarah-quinones/gemm | MIT | `src/cache.rs`: read only cpu0's cache files |
| private-gemm-x86 | 0.1.22 | https://github.com/sarah-quinones/gemm-x64-v2 | MIT | `src/cache.rs`: read only cpu0's cache files; `src/lib.rs` and `src/packing.rs`: bound packing buffers by matrix panels |
| faer-traits | 0.22.1 | https://github.com/sarah-quinones/faer-rs | MIT | `src/lib.rs`: the square root of `f32` and `f64` from faer-traits 0.24 |

## gemm-common and private-gemm-x86: cache-size detection

Both crates (dependencies of faer 0.22) detect cache sizes by opening every file under
`/sys/devices/system/cpu/cpu*/cache/index*/` the first time a matrix product runs: about 5,800
opens per process on a 128-thread machine. When many processes start together the kernel
serializes these, and each process spends ~0.4 s in start-up (measured on a 64-core / 128-thread
AMD node: 1024 axtb CLI runs on 128 workers took 5.87 s; with this patch 0.52 s; see
bench/cluster/cli_throughput.py and bench/results/cluster-9985wx/cli_throughput.json).

The upstream loop overwrites its result with each CPU it visits, so the answer is the last CPU
in directory order; on machines whose cores share one cache layout, reading cpu0 gives the
same answer. The `gemm-common` copy can be removed once upstream releases its cache-detection fix. The
`private-gemm-x86` copy also carries the packing-storage fix below; both patches must be
present upstream before removing that copy and its `[patch.crates-io]` entry.

Reported upstream as [sarah-quinones/gemm#53](https://github.com/sarah-quinones/gemm/issues/53)
(gemm-common) and [sarah-quinones/gemm-x64-v2#8](https://github.com/sarah-quinones/gemm-x64-v2/issues/8)
(private-gemm-x86); both are open, and upstream's `cache.rs` is unpatched.

The patch applies only to builds of this workspace: the CLI, the Python wheels and anything else
built inside this repository, and builds from the Python sdist, which carries this directory
(`crates/axtb-py/third_party` is a symbolic link to it, for maturin; see `pyproject.toml`). Cargo ignores the `[patch]` sections of dependencies, so a project
that depends on the axtb crates from crates.io or from this repository's URL builds the
unpatched gemm crates and pays the start-up cost on many-CPU machines, unless it adds the same
`[patch.crates-io]` entries to its own workspace.

## Matrix-packing storage

The x86 kernel previously reserved two whole detected L3 caches in thread-local storage
before deciding whether a matrix product needed packing. With a 260 MiB detected cache, even
the six-basis-function water density product requested 520 MiB and failed a 256 MiB heap
budget. The copy here bounds each existing cache-sized buffer by the padded whole matrix
panel times the packed depth. Whole dimensions account for recursive outer offsets; LHS
padding is at most 16 elements and RHS storage rounds to the microkernel width. TLS starts empty and
grows to the required storage. Cache detection, tiling and arithmetic are unchanged.

Run the focused regression on x86-64 with AVX2 and FMA:

```sh
python3 scripts/check_packing_budget.py
```

It builds the real vendored kernel in a temporary source copy with a synthetic 260 MiB L3
cache. A 256 MiB allocator budget covers 40 exact-result cases with one and four threads,
including odd dimensions, depth tails beyond 512 and a tall matrix that forces both packed buffers
and recursive offsets. The original kernel exits with status
75 on the first water-sized product. This test uses Rust dependencies only and avoids the
vendored crate's BLAS-dependent development tests. CI runs it separately because
`third_party/` is excluded from the workspace. `--kernel-source PATH` selects an older kernel
copy for a before/after check; the synthetic cache override never changes production source.

Portable sizing and padding tests can also run without building x86 assembly:

```sh
rustc --edition=2021 --test third_party/private-gemm-x86/src/packing.rs -o /tmp/axtb-packing-tests
/tmp/axtb-packing-tests
```

## faer-traits: square root

faer-traits 0.22.1 computes the square root of `f64` and `f32` with `libm::sqrt`, which
libm 0.2 implements as inline assembly: a legacy-SSE `sqrtsd`. The compiler cannot see inside
inline assembly, so in a build for x86-64-v3 (`.cargo/config.toml`) it runs inside faer's
eigensolver loops (tridiagonal QR, divide and conquer) between 256-bit AVX instructions, with
no `vzeroupper` before it. A legacy-SSE instruction while the upper halves of the AVX registers
are in use is slow on some Intel cores: on the performance cores of an Arrow Lake CPU (Lion
Cove), faer's `self_adjoint_evd` took 5-17 times as long as on its efficiency cores, and 12 times
as long as a baseline x86-64 build on the same core (n = 120: 11.1 ms against 0.92 ms; axtb#21).
Older cores pay less (Tiger Lake: a false dependency, invisible in this code).

The patch takes faer-traits 0.24.0's version: `f64::sqrt` and `f32::sqrt` from std (libm's
without std), and the square roots of `MIN_POSITIVE` and its inverse through them. The compiler
then emits `vsqrtsd` in AVX code and `sqrtsd` elsewhere. Both are the correctly rounded IEEE
square root, so results are bit for bit the same. Remove this crate here (and its
`[patch.crates-io]` entry) with the move to faer 0.24, whose faer-traits has the change. faer
0.22 itself still calls `libm::sqrt` in a few places outside the loops (the split of the
threaded tridiagonalization among threads, Bunch-Kaufman), a handful of times per call.

Like the gemm patches it applies only to builds of this workspace. A project that depends on
the axtb crates and builds them for x86-64-v3 or above (`-C target-cpu=x86-64-v3` or `native`)
should add the same `[patch.crates-io]` entry; a baseline build was fast on both kinds of core
without it.
