# GSD.jl

I needed a binary trajectory format for my own simulations in Julia. Having used GSD in Python before and enjoyed its simplicity and features, I decided to create a native Julia implementation rather than wrapping the C library. This package was built extensively with [Claude Code](https://claude.ai/claude-code).

A pure-Julia implementation of the [GSD](https://gsd.readthedocs.io/) (General Simulation Data) binary file format, the native trajectory format for [HOOMD-blue](https://hoomd-blue.readthedocs.io/). No Python, no C dependencies. Reads and writes GSD v1.x/v2.x files and implements the full HOOMD schema.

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

```julia
using GSD

open(HOOMDTrajectory, "output.gsd", "w"; schema_version=(1, 4)) do traj
    N = 100

    for step in 0:99
        cfg = ConfigurationData()
        cfg.step = UInt64(step * 1000)
        cfg.box = Float32[10, 10, 10, 0, 0, 0]

        particles = ParticleData(N=N)
        particles.types = ["A", "B"]
        particles.typeid = UInt32.(rand(0:1, N))
        particles.position = randn(Float32, 3, N)

        bonds = BondData(N=0, M=2)

        # Write directly through the file layer
        gsd = traj.gsd
        is_first = (nframes(gsd) == 0)

        write_chunk(gsd, "configuration/step", cfg.step)
        if is_first
            write_chunk(gsd, "configuration/dimensions", cfg.dimensions)
            write_chunk(gsd, "configuration/box", cfg.box)
            write_chunk(gsd, "particles/N", particles.N)
            write_chunk(gsd, "particles/types",
                        GSD._encode_type_names(particles.types))
            write_chunk(gsd, "particles/typeid", particles.typeid)
        end
        write_chunk(gsd, "particles/position", particles.position)
        end_frame!(gsd)
        is_first && flush(gsd)
    end
end
```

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
| Write frames | `append!(traj, frame)` / `extend!(traj, iterable)` |
| Validate | `validate(frame)` |
| Box matrix | `box_matrix(frame.configuration.box)` |

**Frame properties:** `configuration`, `particles`, `bonds`, `angles`, `dihedrals`, `impropers`, `constraints`, `pairs`, `log`, `state`

### Data Types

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

## Compatibility

- GSD format versions 1.x and 2.x (writes v2.1)
- HOOMD schema versions 1.0 through 1.4
- Files are compatible with [OVITO](https://www.ovito.org/), Python `gsd`, and HOOMD-blue
- Developed and tested with Julia 1.12

## References

- [GSD file format specification](https://gsd.readthedocs.io/en/stable/specification.html)
- [Reference implementation (C/Python)](https://github.com/glotzerlab/gsd)
- [HOOMD-blue](https://hoomd-blue.readthedocs.io/)
