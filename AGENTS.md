# AGENTS.md

Notes for coding agents in this repository. README.md is the reference (physics, options, output formats, how the
deposit works, the tests); this is the short version, with the traps.

## Layout
- `src/sic.hpp`: units, types, the B-spline and window tables (`__constant__`), gather, Boris push, `step()`.
- `src/deposit.cu`: the exact element deposit, curved 1D elements, PIC, the walls' fold, 3D column and phase-space
  images; compiled once per dimension (`-DSIC_DIM=1|2|3`).
- `src/mesh.cu`: initial lattices and particles, Morton sort, refinement.
- `src/fields.cu`: vertex push, Yee update, smoothing, the quake's ground and absorbing layer, diagnostics, initial fields.
- `src/main.cu`: options, the four problems (`set_problem`), the time loop, all output.
- `tests/test.cu`: the tests, 193 checks; they also run the program built next to them.
- `tools/view.py`: plots a run's history.csv and turns its density frames into PNGs (numpy, matplotlib).
- `build/` and `out/` (put runs there) are git-ignored.

## Build
- `make -j6`: `build/sic` (double) and `build/sic-single` (single), about 50 s, no compiler warnings expected.
  `make -j6 build/test build/test-single`: the tests, about 20 s more (plain `make` does not build them).
- nvcc (CUDA 12, tested with 12.9) on the PATH, or `make NVCC=/path/to/nvcc`. CUDA 12.9 accepts gcc up to 14; with a
  newer default gcc nvcc stops with "unsupported GNU version": `make NVCC="nvcc -ccbin g++-14"`.
- The default is `ARCH=sm_86`. For another GPU, `make ARCH=sm_XY` with X.Y from
  `nvidia-smi --query-gpu=compute_cap --format=csv`. A binary built for a newer GPU than the one it runs on fails
  with "no kernel image is available for execution on the device".
- Make does not track ARCH, NVCC or flags: `make clean` after changing them.

## Tests
- On a GPU: `./build/test` and `./build/test-single`, 193 checks each (2.5 and 1 minutes on an RTX 3090 Ti, side by
  side). Each check prints PASS or FAIL and its value; the last line is "ALL PASSED: 0 failure(s)". Scratch runs go to
  `/tmp/sic_test_*` and are removed.
- Run both suites after any change in `src/` (the deposit above all), then the quick test below.

## Quick test (run this first)
```sh
mkdir -p out
./build/sic-single --problem fadeev --dim 2 --steps 300 --no-snapshot --render-every 50 --render sheet_electrons,sheet_positrons --render-scale 5 --output out/p22
python3 tools/view.py out/p22
```
P22 island coalescence (192^2 cells, refinement at 1 cell) through the merger: 5 s on an RTX 3090 Ti, a peak of
about 5.3 GiB of GPU memory, 25 MB written. `out/p22/history.csv` (the viewer prints its first and last rows):
- step 0: magnetic energy 179.50638, kinetic 33.510125, electric 0; 37,056 vertices per species, 148,224 in all.
- step 300, t = 12.4956: magnetic 117.9196, kinetic 91.80004, electric 2.856061, the total within 0.21% of its
  initial 213.0165; about 7.77M vertices per sheet species and 6.05M per background species, 27.6M in all.
- Between runs here the energies differed by about 1e-7 and the vertex counts by about 1e-4: the double-precision
  atomic additions come in a varying order (README, "Accumulation").
- `out/p22/frames_sheet_electrons.png`: two islands (t = 0) pinch into a thin sheet with dense cores (t = 2), are
  drawn together (t = 4 to 8), touch (t = 10.4) and are one island at t = 12.5.
More rows: README, "Build and run".

## Output (details: README, "Output")
- `run.txt`: parameters and species. `timing.txt`: loop seconds, steps, why the run stopped.
- `history.csv`: a row per step: energies, Gauss residual, vertices; per species kinetic energy, vertices, momentum.
- `render/<step>/<species>_n.npy` (`--render-every`): float16 density images, row 0 at the lowest v (2D: v = y; 3D:
  u, v are the two axes besides the view axis, in order).
- `fields/<step>.npy` (`--fields-every`): float32 [10][nz][ny][nx], rho, J, E, B on the Yee grid.
- `phase<k>/<step>/<species>_f.npy`, `spectra_<species>.csv`, `mesh/<step>/*.npy`: phase space, spectra, mesh dumps.
- Unless `--no-snapshot`, the final state as CSV: `fields.csv`, `vertices_<species>.csv`, `elements_<species>.csv`.

## Runtime and disk traps
- Runs and tests need an NVIDIA GPU; on a shared machine go through its scheduler (e.g. `srun --gres=gpu:1 ...`).
- `--output` must name a new directory whose parent exists.
- The final snapshot is large: P22 writes 17 GB of CSV after an 11 s loop. Use `--no-snapshot` unless you need it.
- The whole P22 deck (346 steps) needs more than 16 GiB of GPU memory; `--steps` or `--max-vertices` end it sooner.
- W3D (`--problem weibel --dim 3`): 300 steps take 8 s, but past saturation its fixed mesh stretches and the bisection
  kernel takes over: seconds a step by step 330, about a minute a step past 360; its 600 steps take hours.
- A run prints nothing between its start and its end: follow `history.csv`, flushed every row.

## Conventions
- Inside the code lengths are in cells and times in dx/c; `main.cu` converts plasma units at input and output, and
  kernels only see cells (README, "Units inside").
- Five source files, no `.inc` fragments, no switches between alternative implementations: change code in place.
- Both precisions build from the same sources (`Real`; `-DSIC_SINGLE`): keep both building and passing.
- README, "Known behaviour and limits", lists expected behaviour (energy growth at low orders, depth and size caps).

## Device-code pitfalls (each has cost real time)
- nvcc does not fold `constexpr` helpers with loops, recursion or local tables in device code: build such tables at
  compile time into `__constant__` memory (`tables` in sic.hpp, `scales` in deposit.cu).
- After adding local arrays, check stack frames and spills, e.g.
  `make -B NVCC="nvcc -Xptxas -v" build/single/deposit3.o 2>&1 | grep -E "stack frame|spill"`.
- A big unrolled closed form inlined at many template call sites can double a kernel's SASS and make it spill:
  compare `cuobjdump -res-usage` and `cuobjdump -sass ... | wc -l` of the object before and after.
