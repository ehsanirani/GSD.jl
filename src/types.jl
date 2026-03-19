# Constants
const GSD_MAGIC = 0x65DF65DF65DF65DF
const GSD_INITIAL_INDEX_SIZE = 128
const GSD_INITIAL_NAME_BUFFER_SIZE = 1024  # 16 * 64

# GSD type code → Julia type
const GSD_TYPE_MAP = Dict{UInt8,DataType}(
    0x01 => UInt8,
    0x02 => UInt16,
    0x03 => UInt32,
    0x04 => UInt64,
    0x05 => Int8,
    0x06 => Int16,
    0x07 => Int32,
    0x08 => Int64,
    0x09 => Float32,
    0x0a => Float64,
    0x0b => Int8,   # CHARACTER type — raw bytes, interpreted as UTF-8
)

# GSD type code → byte size
const GSD_TYPE_SIZES = Dict{UInt8,Int}(
    0x01 => 1,
    0x02 => 2,
    0x03 => 4,
    0x04 => 8,
    0x05 => 1,
    0x06 => 2,
    0x07 => 4,
    0x08 => 8,
    0x09 => 4,
    0x0a => 8,
    0x0b => 1,
)

# Julia type → GSD type code (reverse lookup; CHARACTER must be handled separately)
const _JULIA_TO_GSD = Dict{DataType,UInt8}(
    UInt8   => 0x01,
    UInt16  => 0x02,
    UInt32  => 0x03,
    UInt64  => 0x04,
    Int8    => 0x05,
    Int16   => 0x06,
    Int32   => 0x07,
    Int64   => 0x08,
    Float32 => 0x09,
    Float64 => 0x0a,
)

"""
    gsd_type_code(::Type{T}) -> UInt8

Return the GSD type code for Julia type `T`. Throws `ArgumentError` for unsupported types.
"""
function gsd_type_code(::Type{T}) where {T}
    haskey(_JULIA_TO_GSD, T) && return _JULIA_TO_GSD[T]
    throw(ArgumentError("unsupported GSD type: $T"))
end

const GSD_CHARACTER_TYPE = 0x0b

# Error types
abstract type GSDError <: Exception end

struct InvalidGSDFile <: GSDError
    msg::String
end

struct GSDVersionError <: GSDError
    msg::String
end

struct GSDCorruptError <: GSDError
    msg::String
end

struct GSDNamelistFull <: GSDError
    msg::String
end

Base.showerror(io::IO, e::InvalidGSDFile) = print(io, "InvalidGSDFile: ", e.msg)
Base.showerror(io::IO, e::GSDVersionError) = print(io, "GSDVersionError: ", e.msg)
Base.showerror(io::IO, e::GSDCorruptError) = print(io, "GSDCorruptError: ", e.msg)
Base.showerror(io::IO, e::GSDNamelistFull) = print(io, "GSDNamelistFull: ", e.msg)

# Index entry (32 bytes on disk)
struct IndexEntry
    frame::UInt64
    N::UInt64
    location::Int64
    M::UInt32
    id::UInt16
    type_id::UInt8
    flags::UInt8
end
