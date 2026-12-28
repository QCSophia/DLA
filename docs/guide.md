# Building and reading R36

[Home](../README.md) · [Results](../results/README.md) · [中文](../README.zh-CN.md)

## Build on Windows x64

Use a MinGW-w64 x86-64 GCC toolchain with OpenMP, C++17, Windows headers and AVX-512F intrinsics. GCC 15.2.0 was used for the local build. Keep its bin directory on PATH for the runtime DLLs. The simulator uses Win32 memory and file APIs. Native Linux and MSVC builds are currently unsupported.

From the repository root in PowerShell, run

```powershell
g++ -dumpmachine
.\build.ps1
```

Expect an x86_64 MinGW target and four executables in `build`. The script compiles only. It uses `-fno-fast-math -ffp-contract=off` for growth. The AVX-512F function has its own target attribute. Avoid enabling AVX-512 globally if the executable must also run on scalar-only machines.

## Optional small run

The following commands **start new simulations**. Skip them when reviewing the published results. Use new output directories on a local drive without symlinks or junctions. Here the scalar index is selected explicitly. Use `--avx512 1` to request the vector lookup used for the archived full runs.

```powershell
foreach ($kind in 'square', 'tri') {
    $out = ".\runs\$kind-100k"
    if (Test-Path -LiteralPath $out) { throw "Choose a fresh directory for $out" }
    & ".\build\dla_$kind.exe" grow --n 100000 --seed 20261218 --threads 14 --wos 1 --wtl 1 --avx512 0 --out $out
    if ($LASTEXITCODE) { throw "Growth failed for $kind" }
    & ".\build\audit_$kind.exe" "$out\points.csv" "$out\coords.bin"
    if ($LASTEXITCODE) { throw "Audit failed for $kind" }
    Get-FileHash "$out\points.csv" -Algorithm SHA256
}
```

All seven options are required. `--n` counts the origin and ranges from 1 to 4,000,000,000. The seed is an unsigned 64-bit integer. Threads range from 1 to 14. Each switch accepts 0 or 1. A request for AVX-512F falls back to scalar when unavailable. Check the manifest for hardware support and actual vector batches.

The archived 100,000-site tests used the same settings with AVX-512 requested. Their CSV SHA-256 values in `DLA_4B_Source/test.log` are useful reference points. Floating-point library or compiler changes can alter trajectories.

| Lattice | Archived points.csv SHA-256 |
| --- | --- |
| Square | `a08f69de1c3cc757a5711531855dbd3971359b5261b796592d2997271b8a4005` |
| Triangular | `8b389d52544f1d6be7fffdb4efa60ec93c58b61d65de7c09868d42245053967c` |

## Output and storage

- Growth writes `points.part` until it commits `points.csv`, then saves `manifest.json`. Standard output carries JSON progress records. There is no restart from a partial file.
- Each CSV row gives the zero-based particle ID, integer lattice coordinates a and b, running maximum **squared** radius, occupied neighbors before attachment, launch attempts, escapes, updates and rejected direction words. An update may be a jump.
- The matching auditor checks the sequence, occupancy, connectivity, running radius and counters. It writes signed 32-bit coordinate pairs in Windows little-endian order. **Use a fresh destination file** because the auditor truncates its output. Check its exit status and compare the printed site count against the target. A valid prefix alone is insufficient.
- Each full run produced approximately 196 GB of CSV and 32 GB of binary coordinates. Allow additional disk space for temporary files and analysis. The fixed sparse index limits the coordinate range, so a target within the CLI limit does not guarantee completion for every seed.

## How ordered growth works

Start with [square/hp.cpp](../src/square/hp.cpp) or [tri/hp.cpp](../src/tri/hp.cpp). Each worker reads the same frozen cluster. The main thread commits candidates by ID and checks which cells and empty regions earlier attachments affected. It repeats affected walks with the same particle stream. If the launch scale changes, it discards the remaining candidates and restarts at the first uncommitted ID.

A concrete example is in `DLA_4B_Parallel/square_events.csv` inside the [archive](../DLA_4B_Complete.zip). Particle 2 originally proposed (1, 0). That site was still legal after particle 1 attached, yet replay gave (−1, 1). Checking only whether the endpoint was free would miss the change. Particle 8 increased the scale from 4 to 5, invalidating the remaining six candidates in the first batch.

| File in each lattice directory | Responsibility |
| --- | --- |
| `core.hpp` | Directions, projection and squared radius. Square uses a² + b². Triangular uses a² + ab + b² with Cartesian position (a + b/2, √3 b/2). |
| `stream.hpp` | SplitMix64 counter stream with 36 bits for ID and 28 for draw index. Replay restarts the same stream. |
| `index.hpp` | Sparse 64 × 64 occupancy and contact tiles. A 13-level hierarchy supports scalar or vector empty-region queries. |
| `hp.cpp` | Walk on spheres (WOS), walk to line (WtL), local lattice steps, parallel trials, ordered commits and output. |
| `audit.cpp` | Independent check of the ordered point file using a separate occupancy representation. |

WOS skips empty space using projected circle jumps. WtL samples a transverse displacement on a line in the far field and applies distance checks after projection. Both approximate lattice transport. Agreement across thread counts tests the implementation of a given rule. Accuracy against a stepwise lattice walk is a separate question. See the frozen-cluster comparisons and jump diagnostics in the archive.
