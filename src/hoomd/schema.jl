# HOOMD schema data types and chunk name mappings

"""Decode a UInt8 matrix (M×N) into a Vector{String} of N names."""
function _decode_type_names(raw::Matrix{UInt8})
    M, N = size(raw)
    result = String[]
    for i in 1:N
        col = raw[:, i]
        idx = findfirst(==(0x00), col)
        push!(result, idx === nothing ? String(col) : String(col[1:idx-1]))
    end
    return result
end

"""Encode a Vector{String} into a UInt8 matrix (M×N), null-padded, matching HOOMD convention."""
function _encode_type_names(names::Vector{String})
    isempty(names) && return zeros(UInt8, 2, 0)  # 2 rows: a chunk with M=1 reads back as a vector
    M = maximum(ncodeunits, names) + 1  # +1 for null terminator
    N = length(names)
    mat = zeros(UInt8, M, N)
    for (j, s) in enumerate(names)
        bytes = codeunits(s)
        for i in 1:length(bytes)
            mat[i, j] = bytes[i]
        end
    end
    return mat
end

"""Decode CHARACTER type (Vector{String}) or a byte matrix into Vector{String}."""
function _decode_types(data)
    if data isa Vector{String}
        return data
    elseif data isa Matrix{UInt8}
        return _decode_type_names(data)
    elseif data isa Matrix{Int8}  # written by gsd-python
        return _decode_type_names(collect(reinterpret(UInt8, data)))
    else
        error("unexpected type for types chunk: $(typeof(data))")
    end
end

# --- Data types ---

"""
    ConfigurationData()

Time step, dimensionality and box of a frame. The box is `[Lx, Ly, Lz, xy, xz, yz]`.
Set `dimensions = 2` for a two-dimensional system.
"""
mutable struct ConfigurationData
    step::UInt64
    dimensions::UInt8
    box::Vector{Float32}  # [Lx, Ly, Lz, xy, xz, yz]
end

function ConfigurationData()
    ConfigurationData(UInt64(0), UInt8(3), Float32[1, 1, 1, 0, 0, 0])
end

"""
    ParticleData(; N=0)

Per-particle data of a frame, filled with the HOOMD defaults for `N` particles.
Vector quantities are stored as `3×N` (`4×N` for `orientation` and `angmom`) matrices.
`typeid` is 0-based: `typeid[i] == 0` means particle `i` is of type `types[1]`.
"""
mutable struct ParticleData
    N::UInt32
    types::Vector{String}
    typeid::Vector{UInt32}
    position::Matrix{Float32}    # 3×N
    orientation::Matrix{Float32} # 4×N
    velocity::Matrix{Float32}    # 3×N
    acceleration::Matrix{Float32}# 3×N
    mass::Vector{Float32}
    charge::Vector{Float32}
    diameter::Vector{Float32}
    body::Vector{Int32}
    moment_inertia::Matrix{Float32} # 3×N
    angmom::Matrix{Float32}      # 4×N
    image::Matrix{Int32}         # 3×N
    type_shapes::Vector{String}  # JSON strings
end

function ParticleData(; N::Integer=0)
    n = UInt32(N)
    ParticleData(
        n,
        ["A"],                                    # types
        zeros(UInt32, n),                          # typeid
        zeros(Float32, 3, n),                      # position
        repeat(Float32[1, 0, 0, 0], 1, max(n, 0)),# orientation (default [1,0,0,0])
        zeros(Float32, 3, n),                      # velocity
        zeros(Float32, 3, n),                      # acceleration
        ones(Float32, n),                          # mass (default 1.0)
        zeros(Float32, n),                         # charge
        ones(Float32, n),                          # diameter (default 1.0)
        fill(Int32(-1), n),                        # body (default -1)
        zeros(Float32, 3, n),                      # moment_inertia
        zeros(Float32, 4, n),                      # angmom
        zeros(Int32, 3, n),                        # image
        String[],                                  # type_shapes
    )
end

"""
    BondData(; N=0, M=2)

`N` bonded groups of `M` particles each: `M=2` for bonds and pairs, 3 for angles, 4 for
dihedrals and impropers. `group` is an `M×N` matrix. Both `typeid` and the particle
indices in `group` are 0-based.
"""
mutable struct BondData
    N::UInt32
    types::Vector{String}
    typeid::Vector{UInt32}
    group::Matrix{UInt32}  # 2×N for bonds/pairs, 3×N for angles, 4×N for dihedrals/impropers
end

function BondData(; N::Integer=0, M::Integer=2)
    n = UInt32(N)
    BondData(n, String[], zeros(UInt32, n), zeros(UInt32, M, n))
end

const AngleData = BondData
const DihedralData = BondData
const ImproperData = BondData
const PairData = BondData

"""
    ConstraintData(; N=0)

`N` pairwise distance constraints: lengths in `value` and 0-based particle indices in
the `2×N` matrix `group`.
"""
mutable struct ConstraintData
    N::UInt32
    value::Vector{Float32}
    group::Matrix{UInt32}  # 2×N
end

function ConstraintData(; N::Integer=0)
    n = UInt32(N)
    ConstraintData(n, zeros(Float32, n), zeros(UInt32, 2, n))
end

"""
    HOOMDSnapshot(; configuration, particles, bonds, angles, dihedrals, impropers,
                    constraints, pairs, log, state)

A HOOMD frame held in memory, to be written with `append!(traj, snapshot)`. Every
section is optional and starts out with the HOOMD defaults (no particles, no bonds, ...).
`log` and `state` map names to scalars, vectors or matrices.

A snapshot describes the complete state: a section that is left empty is written as
empty, not copied from the previous frame. In a simulation loop, keep one snapshot and
update the fields that change; data equal to the first frame is not stored again.
Only `log` and `state` differ: a name missing from a later frame reads back with its
value from the first frame.

Assigning to a field converts to the stored type, so `Float64` positions or `Int` type
ids are fine.

# Example
```julia
N = 10
snap = HOOMDSnapshot(particles=ParticleData(; N), bonds=BondData(N=N - 1))
snap.configuration.box = [20, 20, 20, 0, 0, 0]
snap.particles.types = ["A"]
snap.bonds.types = ["backbone"]
snap.bonds.group = [(0:N-2)'; (1:N-1)']  # 0-based particle indices

open(HOOMDTrajectory, "chain.gsd", "w") do traj
    for step in 0:100:1000
        snap.configuration.step = step
        snap.particles.position = randn(3, N)
        append!(traj, snap)
    end
end
```
"""
Base.@kwdef mutable struct HOOMDSnapshot
    configuration::ConfigurationData = ConfigurationData()
    particles::ParticleData = ParticleData()
    bonds::BondData = BondData()
    angles::AngleData = BondData(M=3)
    dihedrals::DihedralData = BondData(M=4)
    impropers::ImproperData = BondData(M=4)
    constraints::ConstraintData = ConstraintData()
    pairs::PairData = BondData()
    log::Dict{String,Any} = Dict{String,Any}()
    state::Dict{String,Any} = Dict{String,Any}()
end

const _SECTIONS = (:configuration, :particles, :bonds, :angles, :dihedrals, :impropers,
                   :constraints, :pairs)

_item_count(::ConfigurationData) = 0
_item_count(data) = Int(data.N)

"""Default contents of a section holding `N` items."""
function _default_section(section::Symbol, N)
    section === :configuration && return ConfigurationData()
    section === :particles && return ParticleData(; N)
    section === :constraints && return ConstraintData(; N)
    M = section === :angles ? 3 : section in (:dihedrals, :impropers) ? 4 : 2
    return BondData(; N, M)
end

"""
    validate(frame) -> Bool

Validate that a `HOOMDFrame` or `HOOMDSnapshot` has consistent data. Returns true if
valid, throws an error if invalid.
"""
function validate end  # forward declaration, implemented in HOOMDTrajectory.jl

# Box matrix conversion
"""
    box_matrix(box::Vector{Float32}) -> Matrix{Float64}

Convert HOOMD box parameters [Lx,Ly,Lz,xy,xz,yz] to a 3×3 upper-triangular
box matrix.
"""
function box_matrix(box::Vector{Float32})
    Lx, Ly, Lz, xy, xz, yz = Float64.(box)
    [Lx  xy*Ly  xz*Lz;
     0.0 Ly     yz*Lz;
     0.0 0.0    Lz]
end
