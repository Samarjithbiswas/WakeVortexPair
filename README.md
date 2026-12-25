# WakeVortexPair

The setup behind a short film about why a small plane sometimes waits at an empty runway.
A big aircraft leaves two spinning tubes of air behind it, called wake vortices. This case
shows how such a pair ends: a small ripple grows, the tubes touch, and they join up into rings.

**The solver is not mine.** It is [FluidX3D](https://github.com/ProjectPhysX/FluidX3D) by
Dr. Moritz Lehmann. This repository holds only the files I changed, as its licence asks when
results from an altered version are published. Each file is marked as altered.

## What is here

| File | What I changed |
|---|---|
| `src/setup.cpp` | New setup: two counter-rotating vortices in still air, with a small ripple planted in them. Also saves the air speed and can restart |
| `src/defines.hpp` | `FP16C`, `EQUILIBRIUM_BOUNDARIES` and `SUBGRID` on; benchmark and graphics off |
| `src/lbm.cpp` | Choose the graphics card by name with `AN_REQUIRE_DEVICE`, and stop if it is not there |
| `cases/whole_pair.txt` | The whole life of the pair: 430 x 300 x 400 = 51.6 million cells |
| `cases/slow_start.txt`, `touch_slow.txt`, `rings.txt` | Parts of the same run saved more often, for slow motion |
| `cases/check_32.txt` | The same case on a coarser grid: 13.5 million cells |

`vel_every` sets how often the air speed is saved, and `vel_box` which part of the grid. The program
stops after `block_seconds` and leaves a restart file, `state_0.bin` or `state_1.bin`, in `out_dir`.
Start it again and it goes on from there. The slow-motion parts were started from such a file.

## How to run it

1. Get FluidX3D at commit [`9f3a995`](https://github.com/ProjectPhysX/FluidX3D/tree/9f3a995599740082690ace8cdc7a82b0396adddd).
2. Copy the three files from `src` over the ones in its `src` folder, and compile it as its own documentation says.
3. Set the environment variable `WK_CASE` to the path of a case file, and start the program.

The main case needs a graphics card with about 2 GB free in one block.

## How it compares with theory

| Check, main run | Simulation | Theory |
|---|---|---|
| How fast the pair sinks (cells per step) | 0.009065 | 0.009070 |
| How fast the ripple grows (per time unit) | 0.795 | 0.813 (Crow, 1970) |
| Tilt of the growing ripple | 55 degrees | 51 degrees |

## What it cannot tell you

There is no wing, no ground, no wind and no weather in it, and the Reynolds number (20,000) is
far below flight. The vortex cores are thicker than those of an aircraft. It shows how a pair
breaks up. It does not say how long a wake stays over a runway, and it is not operational guidance.

## Licence

These files are part of FluidX3D and stay under its licence, see `LICENSE.md`: public research,
education and personal use, no commercial use, no military use.

## Reference

S. C. Crow, *Stability theory for a pair of trailing vortices*, AIAA Journal 8 (1970), 2172-2179,
[doi:10.2514/3.6083](https://doi.org/10.2514/3.6083)

Samarjith Biswas, [samarjithbiswas.com](https://samarjithbiswas.com)
