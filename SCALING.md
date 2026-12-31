# Problem sizes for many GPUs

This code runs on one GPU. The sizes below are for versions of it that run on many. **They are a plan: nothing here has
been run on more than one GPU.** They come from runs on one RTX 3090 Ti (24 GB).

The tables count nodes with 4 GPUs of 40 GB. On nodes with 8 GPUs, take half as many. `--max-vertices` is per species and
for one GPU's share: a version that counts the whole box multiplies it by the number of GPUs.

- **Weibel**: a heavy load, nearly the same on every GPU, with a mesh that grows about 15 times.
- **Islands that span several GPUs**: an uneven load; the usual island problem with finer cells.
- **Stars**: the most uneven load.

## Weibel, through saturation

One GPU's share is 128 x 96 x 96 cells. For PX x PY x PZ GPUs:

    --problem weibel --dim 3 --nx 128*PX --lx 12.8*PX --ly 9.6*PY --lz 9.6*PZ

| Nodes | GPUs | Box |
|---|---|---|
| 16 | 4 x 4 x 4 | `--nx 512 --lx 51.2 --ly 38.4 --lz 38.4` |
| 32 | 8 x 4 x 4 | `--nx 1024 --lx 102.4 --ly 38.4 --lz 38.4` |
| 64 | 8 x 8 x 4 | `--nx 1024 --lx 102.4 --ly 76.8 --lz 38.4` |
| 128 | 8 x 8 x 8 | `--nx 1024 --lx 102.4 --ly 76.8 --lz 76.8` |
| 256 | 16 x 8 x 8 | `--nx 2048 --lx 204.8 --ly 76.8 --lz 76.8` |
| 512 | 16 x 16 x 8 | `--nx 2048 --lx 204.8 --ly 153.6 --lz 76.8` |
| 1024 | 16 x 16 x 16 | `--nx 2048 --lx 204.8 --ly 153.6 --lz 153.6` |

With these options alone the mesh is fixed: 113 million tetrahedra per GPU. For the run through saturation add

    --vpc 1 --refine 2 --refine-passes 1 --max-vertices 20000000 --seed 1e-3 --seed-modes 256 --seed-shortest 1.2 --steps 298

- One GPU's share (`--nx 128 --lx 12.8 --ly 9.6 --lz 9.6`) went from 14 to 207 million tetrahedra in 2 minutes and needed
  21.8 GB. Its magnetic energy per volume is 9.0e-5, 1.21e-3 and 1.34e-2 at steps 150, 200 and 250 and peaks at step 285.
  In a box 8 times smaller these numbers vary by up to 40% from seed to seed.
- Memory is the limit: at the end the mesh grows by 28% every 5 steps.
- The seed matters in a big box. The default has at most 4 waves per side of the box, far longer than the filaments. In 2D,
  in a box as big as the one for 1,024 nodes, the magnetic energy peaked at t = 15 with the seed above and at t = 34 with 32
  waves of the default kind and the same amplitude. The 298 steps end at t = 15.5.

## Merging islands that span several GPUs

    --problem fadeev --dim 3 --steps 150 --max-vertices 20000000

| Nodes | Options |
|---|---|
| 16 | `--islands 2 --nx 256` |
| 32 | `--islands 4 --nx 512` |
| 64 | `--islands 8 --nx 1024` |
| 128 | `--islands 16 --nx 2048` |
| 256 | `--islands 32 --nx 4096` |
| 512 | `--islands 64 --nx 8192` |
| 1024 | `--islands 128 --nx 16384` |

The cells are 4 times finer than the default. A GPU has 32 x 32 x 64 of them, so 4 x 4 GPUs share an island. The mesh piles
up in its middle: at step 150 a GPU has 4 million vertices on average and the fullest 3.5 times that (1.4 times at step 50,
2 times at step 100), counted in a thin slice of an island on one GPU. That should fit on 40 GB. The islands have not
merged yet at step 150.

## Stars

    --problem wind --dim 3 --max-vertices 20000000
    --problem quake --dim 3 --max-vertices 20000000

| Nodes | Wind | Quake |
|---|---|---|
| 1 | `--nx 156 --steps 148` | `--nx 140 --steps 200` |
| 2 | `--nx 192 --steps 182` | `--nx 176 --steps 252` |
| 4 | `--nx 240 --steps 228` | `--nx 220 --steps 314` |
| 8 | `--nx 312 --steps 296` | `--nx 280 --steps 400` |
| 16 | `--nx 384 --steps 364` | `--nx 352 --steps 504` |
| 32 | `--nx 480 --steps 455` | `--nx 440 --steps 630` |
| 64 | `--nx 624 --steps 592` | `--nx 560 --steps 802` |
| 128 | `--nx 768 --steps 728` | `--nx 704 --steps 1008` |
| 256 | `--nx 960 --steps 910` | `--nx 880 --steps 1260` |
| 512 | `--nx 1248 --steps 1183` | `--nx 1120 --steps 1604` |
| 1024 | `--nx 1536 --steps 1456` | `--nx 1408 --steps 2016` |

Each row is the default star with finer cells, and stops at half the run. A bigger star (`--radius`) runs out of memory
sooner. The rows split evenly over the GPUs: 2 x 2 x 1 on one node, 2 x 2 x 2 on two, and one side doubles with each row.

**1. Check a small size.** These rows ran on one GPU, in single precision. At the last step:

| Row | Vertices | Tetrahedra | Kinetic energy | Electric energy |
|---|---|---|---|---|
| Wind, 1 node | 6,724,596 | 39,114,314 | 60,886 | 6,364.7 |
| Wind, 2 nodes | 12,538,549 | 73,006,418 | 60,897 | 6,371.3 |
| Wind, 4 nodes | 24,605,374 | 143,361,186 | 60,903 | 6,375.8 |
| Quake, 1 node | 3,722,161 | 21,411,353 | 268.22 | 60,227 |
| Quake, 2 nodes | 7,506,030 | 43,446,576 | 273.56 | 59,205 |
| Quake, 4 nodes | 14,801,721 | 86,097,593 | 264.33 | 58,327 |

**2. Go up from 16 nodes.** At the last step a GPU has 1.6 million vertices on average for the wind and 0.9 million for the
quake. The fullest GPU should have about 6 and 3 million on 16 nodes, 11 and 5 million on 128, and 20 to 30 and 9 million
on 1,024. At 0.5 to 0.8 GB per million vertices, as in this code, that fits on 40 GB without rebalancing, so each row can be
run with and without it. The load is most uneven at the end: time the last steps, too.

**3. Run the whole star, first on 16 nodes.** Leave out `--steps`. After halfway the mesh grows fast in a few places, and
this needs rebalancing: without it the fullest GPU should run out of memory at about 75% of the run on 16 nodes, 65% on
128 and 60% on 1,024. Spread evenly, the whole star should take 25 to 35 million vertices per GPU on 16 nodes. On 1,024
it could be twice that, which may not fit.

The numbers in 2 and 3 are estimates: one-GPU runs cut into equal blocks, and their vertices counted.

## What a version on many GPUs needs for the stars

- Both: one more field array that never changes, the star's own field (its curl is left out of Ampere's law), and no
  elements where the plasma density is zero.
- Wind: the start (`struct Wind` in `src/sic.hpp` has the formulas), four species, and the smoothing of the current: four
  passes of (1 2 1) / 4 along each axis, so four layers of ghost cells or an exchange after each pass. E at the start is
  smoothed the same way.
- Quake: one kernel after the update of E (`k_quake` in `src/fields.cu`). No smoothing.
