# GSD.jl

I needed a binary trajectory format for my own simulations in Julia. Having used GSD in Python before and enjoyed its simplicity and features, I decided to create a native Julia implementation rather than wrapping the C library. This package was built extensively with AI coding agents.

A pure-Julia implementation of the [GSD](https://gsd.readthedocs.io/) (General Simulation Data) binary file format, the native trajectory format for [HOOMD-blue](https://hoomd-blue.readthedocs.io/). No Python, no C dependencies. Reads and writes GSD v1.x/v2.x files and supports the HOOMD schema.

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/ehsanirani/GSD.jl")
```

## Quick Start

### Reading a HOOMD trajectory

```julia
using GSD

open(HOOMDTrajectory, "trajectory.gsd", "r") do traj
    println("Frames: ", length(traj))

    frame = traj[1]  # 1-based indexing
    println("Step: ", frame.configuration.step)
    println("Box: ", frame.configuration.box)
    println("N particles: ", frame.particles.N)
    println("Types: ", frame.particles.types)
    println("Positions: ", size(frame.particles.position))  # (3, N)
    println("N bonds: ", frame.bonds.N)
end
```

### Writing a HOOMD trajectory

Put the data in a `HOOMDSnapshot` and append it. Here a bead-spring chain:

```julia
using GSD

N = 100
snap = HOOMDSnapshot(particles=ParticleData(; N), bonds=BondData(N=N - 1))
snap.configuration.box = [50, 50, 50, 0, 0, 0]  # Lx, Ly, Lz, xy, xz, yz
snap.particles.types = ["A", "B"]
snap.particles.typeid = rand(0:1, N)            # 0-based
snap.bonds.types = ["backbone"]
snap.bonds.group = [(0:N-2)'; (1:N-1)']         # 2×(N-1), 0-based particle indices

open(HOOMDTrajectory, "output.gsd", "w") do traj
    for step in 0:1000:99_000
        snap.configuration.step = step
        snap.particles.position = randn(3, N)   # 3×N
        snap.particles.image = zeros(Int, 3, N)
        snap.log["energy"] = rand()
        append!(traj, snap)
    end
end
```

- Every section of a snapshot is optional and starts with the HOOMD defaults. Assigned values are converted to the stored type (`Float32`, `UInt32`, ...).
- A snapshot describes the complete state, so keep one and update it in the loop. If a later snapshot has no bonds, that frame has no bonds.
- Data equal to the first frame is not stored again, so the topology above is written once.
- `append!` checks array sizes and indices before writing.
- Put every `log` name in the first frame. If a name first appears later, OVITO rejects the file, gsd-python fails on later frames that lack it, and `read_log` skips it.
- Use mode `"a"` to continue an existing file.

### Reading log data

```julia
using GSD

logs = read_log("trajectory.gsd")
# Dict with one entry per chunk, each a Vector over frames
steps = logs["configuration/step"]
```

### Low-level file layer

The file layer (`GSDFile`) is schema-agnostic and works with any GSD file:

```julia
using GSD

# Read
open(GSDFile, "file.gsd", "r") do f
    println(nframes(f))
    println(find_chunk_names(f))
    data = read_chunk(f, 0, "particles/position")  # 0-based frames
    println(chunk_exists(f, 0, "particles/velocity"))
end

# Write
open(GSDFile, "new.gsd", "w"; schema="hoomd", schema_version=(1, 4)) do f
    write_chunk(f, "my/data", Float64[1.0, 2.0, 3.0])
    end_frame!(f)
end

# Append
open(GSDFile, "file.gsd", "a") do f
    write_chunk(f, "my/data", Float64[4.0, 5.0, 6.0])
    end_frame!(f)
end
```

## Features

### File Layer (`GSDFile`)

| Feature | API |
|---------|-----|
| Open (read, write, append, read-write) | `GSDFile(path, mode)` |
| Read chunk | `read_chunk(f, frame, name)` |
| Write chunk | `write_chunk(f, name, data)` |
| End frame / flush | `end_frame!(f)` / `flush(f)` |
| Check chunk existence | `chunk_exists(f, frame, name)` |
| List chunk names | `find_chunk_names(f, prefix)` |
| Frame count | `nframes(f)` / `length(f)` |
| Truncate / upgrade | `truncate!(f)` / `upgrade!(f)` |
| File metadata | `schema(f)`, `application(f)`, `schema_version(f)`, `gsd_version(f)` |
| Do-block (auto-close) | `open(GSDFile, path, mode) do f ... end` |

**File modes:** `"r"` (read-only), `"w"` (create/overwrite), `"x"` (exclusive create), `"a"` (append), `"r+"` (read-write)

**Supported types:** `UInt8`, `UInt16`, `UInt32`, `UInt64`, `Int8`, `Int16`, `Int32`, `Int64`, `Float32`, `Float64`, and `Vector{String}` (CHARACTER type)

### HOOMD Schema Layer (`HOOMDTrajectory`)

| Feature | API |
|---------|-----|
| Open trajectory | `HOOMDTrajectory(path, mode)` |
| Frame access (1-based) | `traj[i]` returns lazy `HOOMDFrame` |
| Iteration | `for frame in traj` |
| Slicing | `traj[5:10]` returns `HOOMDTrajectoryView` |
| Frame-0 inheritance | Automatic fallback for missing chunks |
| Read log time-series | `read_log(path; scalar_only, pattern)` |
| Build a frame in memory | `HOOMDSnapshot(; particles, bonds, ...)` |
| Write frames (snapshots or frames of another file) | `append!(traj, frame)` / `extend!(traj, iterable)` |
| Validate | `validate(frame)` |
| Box matrix | `box_matrix(frame.configuration.box)` |

**Frame properties:** `configuration`, `particles`, `bonds`, `angles`, `dihedrals`, `impropers`, `constraints`, `pairs`, `log`, `state`

### Data Types

- `HOOMDSnapshot` -- a frame in memory, with the same properties as `HOOMDFrame`
- `ConfigurationData` -- step, dimensions, box
- `ParticleData` -- N, types, typeid, position, orientation, velocity, acceleration, mass, charge, diameter, body, moment_inertia, angmom, image, type_shapes
- `BondData` (also `AngleData`, `DihedralData`, `ImproperData`, `PairData`) -- N, types, typeid, group
- `ConstraintData` -- N, value, group

## Data Layout

`read_chunk` returns data shaped by the chunk's N (rows) and M (columns):

| N | M | Return type |
|---|---|-------------|
| 1 | 1 | Scalar |
| >1 | 1 | `Vector{T}` of length N |
| any | >1 | `Matrix{T}` of size (M, N) |

Matrices use Julia's column-major layout: `position[:, i]` gives the coordinates of particle `i`.

A file does not record whether a single value was written as a scalar or as a one-element vector, so `read_chunk` always returns a scalar for it. The HOOMD layer knows the number of items: in frames and in `read_log`, per-item data (the fields of `particles`, `bonds`, ... and logs named `log/particles/*`, `log/bonds/*`, ...) is a vector also if there is only one item.

## Compatibility

- GSD format versions 1.x and 2.x (writes v2.1)
- Reads HOOMD schema versions 1.x and 2.x (writes 1.4 by default). Double-precision data in 2.x files is rounded to `Float32` in frames; `read_chunk` returns the stored values
- Tested with [OVITO](https://www.ovito.org/) for visualization
- Developed and tested with Julia 1.12 and 1.13

## References

- [GSD file format specification](https://gsd.readthedocs.io/en/stable/specification.html)
- [Reference implementation (C/Python)](https://github.com/glotzerlab/gsd)
- [HOOMD-blue](https://hoomd-blue.readthedocs.io/)

## License

[MIT](LICENSE). Parts of the design follow the original GSD library (BSD 2-Clause), see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
