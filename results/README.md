# Reading the four-billion-site experiments

[Home](../README.md) · [Implementation guide](../docs/guide.md) · [Download the archive](../DLA_4B_Complete.zip)

Each cluster contains the seed and 3,999,999,999 attachments. Both runs used seed `20261218` on a Ryzen 7 7800X3D under Windows. They ran separately. See the [square manifest](square_manifest.json) and [triangular manifest](tri_manifest.json) for the actual counters.

## What changes with radius?

![Cumulative mass and the local doubling slope for the two lattices](fig2.png)

The left panel plots cumulative mass against radius in lattice spacings. The right panel plots the local doubling slope, log₂[M(<2r)/M(<r)], at the normalized radius √2 r/Rg. Blue solid curves show the square lattice. Orange dashed curves show the triangular lattice. The dotted lines are visual references.

For a direct comparison, these are least-squares slopes of log M(<r) against log r at 61 log-spaced radii rounded to integers.

| Radius interval | Square | Triangular |
| --- | ---: | ---: |
| 100–10,000 | 1.6732 | 1.6980 |
| 1,000–100,000 | 1.6452 | 1.7145 |
| 10,000–100,000 | 1.6287 | 1.6945 |
| 100,000–300,000 | 1.4528 | 1.6586 |

The last window reaches about 51% of the square cluster's maximum radius and 80% of the triangular cluster's. For a comparison relative to cluster size, use the windows scaled by the radius of gyration in [fits.csv](fits.csv). The observations come from one cluster per lattice. Overlapping windows share particles and cannot be treated as independent replicates.

In the CSV, `mass` uses absolute radii or fractions of the final radius of gyration. `Rg` and `Rmax` use growth checkpoints in millions of sites and report log radius against log site count. These slopes have a different meaning. For all rows, `start` and `end` give the actual integer endpoints.

## How does the implementation scale?

![Throughput per 100 million sites and numbers of retried or discarded walks](fig5.png)

Each interval contains 100 million sites. The left panel shows throughput in units of 10,000 sites per second. The right shows retries (solid) and discarded candidates (dashed) in millions. A retry recomputes a walk before commit. A discard invalidates the rest of a batch after a scale change. Neither count adds sites to the cluster.

| Metric | Square | Triangular |
| --- | ---: | ---: |
| Mean sites/s over growth | 265,089 | 251,235 |
| Peak working set, GiB | 9.74 | 11.80 |
| Retries | 22,427,448 | 24,288,968 |
| Discarded candidates | 49,060,560 | 31,420,984 |
| CSV size, decimal GB | 195.76 | 196.84 |

Mean throughput is the total site count divided by the simulation's reported seconds. The timer includes initialization of the index and CSV writing through the final flush. It excludes the separate audit, coordinate export and analysis.

## Does vector lookup always help?

The [benchmark table](benchmarks.csv) includes four repeats per configuration at one million sites per lattice. The values below are median seconds with both WOS and WtL enabled. The separate 1,500-site experiments compare transport rules and are excluded here.

| Threads | Index lookup | Square | Triangular |
| ---: | --- | ---: | ---: |
| 1 | Scalar (S) | 8.516 | 9.594 |
| 1 | AVX-512F (V) | 10.568 | 11.939 |
| 14 | Scalar (P) | **3.993** | **4.622** |
| 14 | AVX-512F (PV) | 4.805 | 5.574 |

The 14-thread scalar configuration was quickest in this small comparison. The full runs used PV. There is no corresponding four-billion-site scalar timing here. The 16 archived CSV hashes for each lattice agree at one million sites. This checks consistency across those configurations at that size.

## Verification and provenance

Run `python tools/verify.py --check-source` at the repository root. The [verifier](../tools/verify.py) reads the ZIP without extracting or executing its contents. The ZIP's SHA-256 is `30d1345a6b1696f787a50982baae8fc9405b433c0b2d5d9f968cd2b5bbf3bc04`.

| Archive location | Contents |
| --- | --- |
| `DLA_4B.pdf` | Chinese report with derivations, experiments and appendices |
| `DLA_4B_Source/` | Reference C++ code, build script and 100,000-site test log |
| `DLA_4B_Parallel/` | First 3,000 non-seed events per lattice, one-million-site counts and serial comparison records |
| `DLA_4B_Supplement/` | Histograms, density maps, checkpoint tables, fits, figures and validation scripts |
| `DLA_4B_Legacy/` | Earlier experiments, separate from R36 |

The public tables and figures are byte-for-byte copies of the supplement. The analyzer binned each complete coordinate stream into a 2,400 × 2,400 map and a 600,000-bin radial histogram. Each map pixel spans 500 lattice spacings per side. Each histogram bin counts sites with i ≤ r < i + 1. The [paired image](fig1.png) uses the same nonlinear color scaling for both maps.

The archive contains summaries and recorded comparisons. Without the original point streams, the verifier cannot recompute their CSV hashes, independently audit all attachments or recover individual trajectories. The archive also contains scripts that launch growth experiments. Only the top-level verifier is needed to inspect the published results.
