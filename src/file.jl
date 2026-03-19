mutable struct GSDFile
    io::IO
    path::String
    mode::String
    header::GSDHeader
    index::Vector{IndexEntry}
    names::Vector{String}
    name_to_id::Dict{String,UInt16}
    is_open::Bool
end

"""
    GSDFile(path, [mode="r"])

Open a GSD file. Supported modes for read-only: `"r"`.
Write modes (`"w"`, `"x"`, `"a"`, `"r+"`) are added by the write module.
"""
function GSDFile(path::AbstractString, mode::AbstractString="r")
    if mode == "r"
        io = open(path, "r")
        try
            hdr = read_header(io)
            names, name_to_id = read_namelist(io, hdr.namelist_location,
                                              hdr.namelist_allocated_entries,
                                              hdr.gsd_version)
            index = read_index(io, hdr.index_location, hdr.index_allocated_entries)
            return GSDFile(io, String(path), mode, hdr, index, names, name_to_id, true)
        catch
            close(io)
            rethrow()
        end
    else
        throw(ArgumentError("unsupported mode: \"$mode\" (read-only supports \"r\")"))
    end
end

"""
    read_chunk(f::GSDFile, frame::Integer, name::AbstractString) -> Array

Read a data chunk from the file. Returns:
- A scalar for N=1, M=1
- A Vector for M=1
- A Matrix (M×N, column-major) for M>1
For CHARACTER type (type 11), returns a `Vector{String}` by splitting on null bytes.
"""
function read_chunk(f::GSDFile, frame::Integer, name::AbstractString)
    f.is_open || throw(ArgumentError("file is closed"))

    id = get(f.name_to_id, name, nothing)
    id === nothing && throw(KeyError(name))

    entry = find_chunk(f.index, UInt64(frame), id, f.header.gsd_version)
    entry === nothing && throw(KeyError("chunk '$name' not found in frame $frame"))

    T = GSD_TYPE_MAP[entry.type_id]
    N = Int(entry.N)
    M = Int(entry.M)

    seek(f.io, entry.location)

    if entry.type_id == GSD_CHARACTER_TYPE
        # CHARACTER type: read raw bytes, split into strings on null bytes
        nbytes = N * M
        raw = read(f.io, nbytes)
        # Split into N strings, each of length M (null-padded)
        strings = String[]
        for i in 0:N-1
            chunk = raw[i*M+1:(i+1)*M]
            idx = findfirst(==(0x00), chunk)
            if idx === nothing
                push!(strings, String(chunk))
            else
                push!(strings, String(chunk[1:idx-1]))
            end
        end
        return strings
    end

    total = N * M
    data = Vector{T}(undef, total)
    read!(f.io, data)

    if M == 1 && N == 1
        return data[1]
    elseif M == 1
        return data
    else
        # Reshape to (M, N) — GSD stores row-major, Julia is column-major
        # Data on disk: N rows of M columns each (row-major)
        # We want matrix[col, row] = data[(row-1)*M + col]
        return reshape(data, M, N)
    end
end

"""
    chunk_exists(f::GSDFile, frame::Integer, name::AbstractString) -> Bool

Check if a chunk exists in the given frame.
"""
function chunk_exists(f::GSDFile, frame::Integer, name::AbstractString)
    f.is_open || throw(ArgumentError("file is closed"))
    id = get(f.name_to_id, name, nothing)
    id === nothing && return false
    return find_chunk(f.index, UInt64(frame), id, f.header.gsd_version) !== nothing
end

"""
    find_chunk_names(f::GSDFile, [prefix=""]) -> Vector{String}

Return all chunk names matching the given prefix. If no prefix is given,
returns all chunk names in the file.
"""
function find_chunk_names(f::GSDFile, prefix::AbstractString="")
    f.is_open || throw(ArgumentError("file is closed"))
    if isempty(prefix)
        return copy(f.names)
    end
    return filter(n -> startswith(n, prefix), f.names)
end

"""
    nframes(f::GSDFile) -> Int

Return the number of frames in the file.
"""
nframes(f::GSDFile) = count_frames(f.index)

Base.length(f::GSDFile) = nframes(f)
Base.isopen(f::GSDFile) = f.is_open

function Base.close(f::GSDFile)
    if f.is_open
        close(f.io)
        f.is_open = false
    end
    nothing
end

# Properties
schema(f::GSDFile) = f.header.schema
application(f::GSDFile) = f.header.application

function schema_version(f::GSDFile)
    v = f.header.schema_version
    (Int(v >> 16), Int(v & 0xFFFF))
end

function gsd_version(f::GSDFile)
    v = f.header.gsd_version
    (Int(v >> 16), Int(v & 0xFFFF))
end

"""
    open(::Type{GSDFile}, path, [mode="r"]) do f ... end

Open a GSD file, execute the block, and ensure the file is closed.
"""
function Base.open(::Type{GSDFile}, path::AbstractString, mode::AbstractString="r")
    f = GSDFile(path, mode)
    try
        return f
    catch
        close(f)
        rethrow()
    end
end

function Base.open(func::Function, ::Type{GSDFile}, path::AbstractString, mode::AbstractString="r")
    f = GSDFile(path, mode)
    try
        return func(f)
    finally
        close(f)
    end
end
