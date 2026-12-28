# Diffusion-limited aggregation on two lattices

[中文说明](README.zh-CN.md) · [Results and benchmarks](results/README.md) · [Build and usage](docs/guide.md) · [Contributing](CONTRIBUTING.md)

How much does the lattice change a growing cluster? These two aggregates started at the origin and grew to **four billion occupied sites each**. The square lattice produced four long arms. The triangular lattice produced a denser branching pattern within a smaller radius.

![Four billion sites per cluster. A blue cross on the square lattice, left, and a more compact orange cluster on the triangular lattice, right.](results/fig1.png)

*Both panels use the same spatial scale. Each bar spans 100,000 lattice spacings.* [Square detail](square4b_preview.png) · [Triangular detail](tri4b_preview.png)

| Lattice | Growth time | Peak working set | Maximum radius | Run record |
| --- | ---: | ---: | ---: | --- |
| Square | 4.191 h | 9.74 GiB | 585,115 | [JSON](results/square_manifest.json) |
| Triangular | 4.423 h | 11.80 GiB | 375,166 | [JSON](results/tri_manifest.json) |

These are single runs on an AMD Ryzen 7 7800X3D under Windows, with 14 OpenMP threads, seed `20261218`, WOS, WtL and AVX-512F. Growth timing excludes the subsequent audit. [Explore the measurements and limitations](results/README.md).

## Check the results without growing a cluster

From the repository root, use Python 3.10+ on any platform. No third-party packages, compiler or separate dataset are needed.

```sh
python tools/verify.py --check-source
```

The [verifier](tools/verify.py) reads the [research archive](DLA_4B_Complete.zip) in place. It checks the source snapshot, 77 file checksums, both density maps and radial histograms, recorded parallel decisions and benchmark hashes. It recomputes **36 fits** and prints `All checks passed` on success. Omit `--check-source` to check just the historical results after editing the C++ files.

Try comparing the first four rows of [fits.csv](results/fits.csv). Moving the radius window changes the estimated square-lattice slope from 1.6732 to 1.4528, even though both fits have R² above 0.998. The fitted range matters.

## Build the C++17 programs

On Windows x64 with MinGW-w64 GCC and OpenMP on PATH, run this in PowerShell.

```powershell
.\build.ps1
```

This builds two simulators and two independent output auditors in `build\`. AVX-512F is optional at runtime. See the [usage guide](docs/guide.md) for small examples, output formats, and storage requirements. The full coordinate streams take hundreds of gigabytes and are omitted from this repository.

## Read the implementation

The [square](src/square/) and [triangular](src/tri/) directories contain the R36 source used for the measurements. Each worker proposes a walk on a snapshot of the cluster. The main thread commits in particle order and replays walks affected by earlier attachments. [Particle 2 in the archived example](docs/guide.md#how-ordered-growth-works) shows why a legal endpoint alone is insufficient.

Walk on spheres and walk to line accelerate motion through empty regions. Projection back to a lattice introduces approximations. The parallel checks establish agreement for the tested cases, and the two large clusters illustrate finite-size behavior. Neither establishes a universal fractal dimension.

The original [single-file implementation](dla_fastest.cpp) and [alternate version](dla_fastest_nobfix.cpp) remain available for historical comparison. The build script targets R36.

## Contribute and cite

[Report an issue](https://github.com/QCSophia/DLA/issues) or see the [contribution guide](CONTRIBUTING.md). For research use, cite the [software](CITATION.cff) with the commit, lattice and run parameters.

The project's source code and scripts are available under the [MIT License](LICENSE). The paper, figures and experimental data retain their existing rights and are excluded from the software license.
