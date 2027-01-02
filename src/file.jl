mutable struct GSDFile
    io::IO
    path::String
    mode::String
    header::GSDHeader
    index::Vector{IndexEntry}
    names::Vector{String}
    name_to_id::Dict{String,UInt16}
    is_open::Bool
    # Write-related fields
    _write_buffer::Any   # WriteBuffer or nothing (set by write.jl)
    _file_end::Int64     # current end of file position
    max_write_buffer_size::Int  # default 1 MiB
end

"""
    GSDFile(path, [mode="r"]; application="", schema="", schema_version=(0,0))

Open a GSD file.

Modes:
- `"r"`: read-only
- `"w"`: create (overwrite existing)
- `"x"`: exclusive create (error if exists)
- `"a"`: append (write-only to existing)
- `"r+"`: read-write on existing
"""
function GSDFile(path::AbstractString, mode::AbstractString="r";
                 application::AbstractString="",
                 schema::AbstractString="",
                 schema_version::Tuple{Int,Int}=(0, 0))
    if mode == "r"
        io = open(path, "r")
        try
            hdr = read_header(io)
            names, name_to_id = read_namelist(io, hdr.namelist_location,
                                              hdr.namelist_allocated_entries,
                                              hdr.gsd_version)
            index = read_index(io, hdr.index_location, hdr.index_allocated_entries)
            file_end = _get_file_end(io)
            return GSDFile(io, String(path), mode, hdr, index, names, name_to_id,
                           true, nothing, file_end, 1024 * 1024)
        catch
            close(io)
            rethrow()
        end
    elseif mode == "w"
        return _create_gsd_file(path, false, application, schema, schema_version)
    elseif mode == "x"
        return _create_gsd_file(path, true, application, schema, schema_version)
    elseif mode == "a"
        return _open_existing_for_write(path, "a")
    elseif mode == "r+"
        return _open_existing_for_write(path, "r+")
    else
        throw(ArgumentError("unsupported mode: \"$mode\""))
    end
end

function _get_file_end(io::IO)
    pos = position(io)
    seekend(io)
    file_end = position(io)
    seek(io, pos)
    return Int64(file_end)
end

"""
    read_chunk(f::GSDFile, frame::Integer, name::AbstractString) -> Array

Read a data chunk from the file. Returns:
- A scalar for N=1, M=1, also if the chunk was written from a one-element vector
- A Vector for M=1
- A Matrix (M×N, column-major) for M>1
For CHARACTER type (type 11), returns a `Vector{String}` by splitting on null bytes.
"""
function read_chunk(f::GSDFile, frame::Integer, name::AbstractString)
    f.is_open || throw(ArgumentError("file is closed"))
    f.mode in ("r", "r+") || throw(ArgumentError("file not opened for reading"))

    id = get(f.name_to_id, name, nothing)
    id === nothing && throw(KeyError(name))

    entry = find_chunk(f.index, UInt64(frame), id, f.header.gsd_version)
    entry === nothing && throw(KeyError("chunk '$name' not found in frame $frame"))

    T = GSD_TYPE_MAP[entry.type_id]
    N = Int(entry.N)
    M = Int(entry.M)

    seek(f.io, entry.location)

    if entry.type_id == GSD_CHARACTER_TYPE
        nbytes = N * M
        raw = read(f.io, nbytes)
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
        if f.mode in ("w", "x", "a", "r+") && f._write_buffer !== nothing
            # Store a frame that was not ended
            wb = f._write_buffer
            any(e -> e.frame == wb.current_frame, wb.entries) && end_frame!(f)
            flush(f)
        end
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
    open(::Type{GSDFile}, path, [mode="r"]; kwargs...) do f ... end

Open a GSD file, execute the block, and ensure the file is closed.
"""
function Base.open(::Type{GSDFile}, path::AbstractString, mode::AbstractString="r"; kwargs...)
    GSDFile(path, mode; kwargs...)
end

function Base.open(func::Function, ::Type{GSDFile}, path::AbstractString, mode::AbstractString="r"; kwargs...)
    f = GSDFile(path, mode; kwargs...)
    try
        return func(f)
    finally
        close(f)
    end
end
