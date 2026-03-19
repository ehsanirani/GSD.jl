struct GSDHeader
    magic::UInt64
    index_location::UInt64
    index_allocated_entries::UInt64
    namelist_location::UInt64
    namelist_allocated_entries::UInt64
    schema_version::UInt32
    gsd_version::UInt32
    application::String
    schema::String
    reserved::Vector{UInt8}
end

function _read_fixed_string(io::IO, n::Int)
    bytes = read(io, n)
    # Find first null byte
    idx = findfirst(==(0x00), bytes)
    if idx === nothing
        return String(bytes)
    else
        return String(bytes[1:idx-1])
    end
end

"""
    read_header(io::IO) -> GSDHeader

Read and validate the 256-byte GSD header from the beginning of `io`.
"""
function read_header(io::IO)
    seek(io, 0)

    magic = read(io, UInt64)
    if magic != GSD_MAGIC
        throw(InvalidGSDFile("not a GSD file (bad magic number: 0x$(string(magic, base=16)))"))
    end

    index_location = read(io, UInt64)
    index_allocated_entries = read(io, UInt64)
    namelist_location = read(io, UInt64)
    namelist_allocated_entries = read(io, UInt64)
    schema_version = read(io, UInt32)
    gsd_version = read(io, UInt32)

    # Validate version: accept [1.0, 3.0)
    ver_major = gsd_version >> 16
    if ver_major < 1 || ver_major >= 3
        throw(GSDVersionError("unsupported GSD version: $(ver_major).$(gsd_version & 0xFFFF)"))
    end

    application = _read_fixed_string(io, 64)
    schema = _read_fixed_string(io, 64)
    reserved = read(io, 80)

    GSDHeader(magic, index_location, index_allocated_entries,
              namelist_location, namelist_allocated_entries,
              schema_version, gsd_version, application, schema, reserved)
end
