# Contributing to DLA

[Issues](https://github.com/QCSophia/DLA/issues) and pull requests are welcome in English or Chinese. You can work on the analysis or documentation using Python 3.10+ on any platform. No large simulation is required.

## Useful starting points

- Add a reader for the radial histograms with a small test for the strict radius boundary.
- Help separate the Windows allocation, file commit and memory reporting code from the lattice logic.
- Compare the two lattice projections or add a worked example of a parallel retry using the archived event tables.

## Check a change

Run `python tools/verify.py` from the root. Add `--check-source` if the C++ files should still match the R36 snapshot. This validates the published evidence. It cannot test a new growth rule.

For C++ changes, run `.\build.ps1` on Windows x64 with MinGW-w64. Mention which builds or checks you ran. If a change affects random draws, projection, jump selection, replay order or contact detection, explain the expected effect on trajectories. State which lattices are affected. A small, reproducible counterexample is useful.

Keep the original ZIP and the matching files in `results/` intact. Put any new experimental summaries in a separate, clearly named location. Leave raw point streams, binaries and personal machine paths out of commits.

## Reporting a problem

Include the commit, operating system, compiler or Python version, minimal command, and expected and actual output. For growth issues, include the lattice, seed, target size, threads, switches and the first failing ID if available. Remove private paths from logs. A short excerpt or a digest is usually enough.

For timing claims, give the CPU, build flags, number of repeats, measurement boundaries and whether the vector path was active. Compare like-for-like inputs and report any output mismatch.
