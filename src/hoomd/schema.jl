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

mutable struct ConfigurationData
    step::UInt64
    dimensions::UInt8
    box::Vector{Float32}  # [Lx, Ly, Lz, xy, xz, yz]
end

function ConfigurationData()
    ConfigurationData(UInt64(0), UInt8(3), Float32[1, 1, 1, 0, 0, 0])
end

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
    validate(frame::HOOMDFrame) -> Bool

Validate that a HOOMD frame has consistent data. Returns true if valid,
throws an error if invalid.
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
