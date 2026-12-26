# Write buffer and write operations for GSDFile

mutable struct WriteBuffer
    data::Vector{UInt8}        # accumulated chunk data
    entries::Vector{IndexEntry} # index entries for buffered data
    current_frame::UInt64      # current frame being written
    n_written_frames::UInt64   # number of completed frames
end

WriteBuffer() = WriteBuffer(UInt8[], IndexEntry[], UInt64(0), UInt64(0))

"""
    write_header(io::IO, header::GSDHeader)

Write a 256-byte GSD header to `io`.
"""
function write_header(io::IO, header::GSDHeader)
    seek(io, 0)
    write(io, header.magic)
    write(io, header.index_location)
    write(io, header.index_allocated_entries)
    write(io, header.namelist_location)
    write(io, header.namelist_allocated_entries)
    write(io, header.schema_version)
    write(io, header.gsd_version)
    _write_fixed_string(io, header.application, 64)
    _write_fixed_string(io, header.schema, 64)
    write(io, zeros(UInt8, 80))  # reserved
    nothing
end

function _write_fixed_string(io::IO, s::AbstractString, n::Int)
    bytes = Vector{UInt8}(codeunits(s))
    if length(bytes) >= n
        write(io, bytes[1:n])
    else
        write(io, bytes)
        write(io, zeros(UInt8, n - length(bytes)))
    end
end

"""
    gsd_type_from_julia(::Type{T}) -> UInt8

Map a Julia element type to a GSD type code. Strings map to CHARACTER (11).
"""
function gsd_type_from_julia(::Type{T}) where {T}
    haskey(_JULIA_TO_GSD, T) && return _JULIA_TO_GSD[T]
    throw(ArgumentError("unsupported element type for GSD: $T"))
end

"""
    write_chunk(f::GSDFile, name::AbstractString, data)

Write a data chunk to the current frame. `data` can be:
- A scalar (N=1, M=1)
- A Vector (N=length, M=1)
- A Matrix (M×N, column-major)
- A Vector{String} (written as CHARACTER type)
"""
function write_chunk(f::GSDFile, name::AbstractString, data)
    f.is_open || throw(ArgumentError("file is closed"))
    f.mode in ("w", "x", "a", "r+") || throw(ArgumentError("file not opened for writing"))

    # Get or assign name ID
    id = get(f.name_to_id, name, nothing)
    if id === nothing
        id = UInt16(length(f.names))
        id >= 0xFFFF && throw(GSDNamelistFull("maximum of 65535 unique chunk names reached"))
        push!(f.names, name)
        f.name_to_id[name] = id
    end

    # Serialize data
    if data isa Vector{String}
        # CHARACTER type: each string padded to max length
        M = maximum(ncodeunits, data; init=0) + 1  # +1 for null terminator
        N = length(data)
        buf = zeros(UInt8, N * M)
        for (i, s) in enumerate(data)
            bytes = Vector{UInt8}(codeunits(s))
            offset = (i - 1) * M
            buf[offset+1:offset+length(bytes)] .= bytes
            # remaining bytes are already 0 (null padding)
        end
        type_id = GSD_CHARACTER_TYPE
        _write_chunk_bytes(f, id, buf, UInt64(N), UInt32(M), type_id)
    elseif data isa AbstractMatrix
        T = eltype(data)
        type_id = gsd_type_from_julia(T)
        M = UInt32(size(data, 1))
        N = UInt64(size(data, 2))
        buf = reinterpret(UInt8, vec(data))
        _write_chunk_bytes(f, id, buf, N, M, type_id)
    elseif data isa AbstractVector
        T = eltype(data)
        type_id = gsd_type_from_julia(T)
        N = UInt64(length(data))
        buf = reinterpret(UInt8, data)
        _write_chunk_bytes(f, id, buf, N, UInt32(1), type_id)
    else
        # Scalar
        T = typeof(data)
        type_id = gsd_type_from_julia(T)
        arr = [data]
        buf = reinterpret(UInt8, arr)
        _write_chunk_bytes(f, id, buf, UInt64(1), UInt32(1), type_id)
    end
    nothing
end

function _write_chunk_bytes(f::GSDFile, id::UInt16, buf::AbstractVector{UInt8},
                            N::UInt64, M::UInt32, type_id::UInt8)
    wb = f._write_buffer

    # Determine write location: current end of file + buffered data
    location = Int64(f._file_end + length(wb.data))

    # Create index entry
    entry = IndexEntry(wb.current_frame, N, location, M, id, type_id, 0x00)
    push!(wb.entries, entry)

    # Append data to buffer
    append!(wb.data, buf)

    # If buffer exceeds max size, flush
    if length(wb.data) > f.max_write_buffer_size
        flush(f)
    end
    nothing
end

"""
    end_frame!(f::GSDFile)

End the current frame and start a new one. Does NOT flush data to disk.
"""
function end_frame!(f::GSDFile)
    f.is_open || throw(ArgumentError("file is closed"))
    f.mode in ("w", "x", "a", "r+") || throw(ArgumentError("file not opened for writing"))
    f._write_buffer.current_frame += 1
    f._write_buffer.n_written_frames += 1
    nothing
end

# Heapsort for index entries by (frame, id)
function _index_less(a::IndexEntry, b::IndexEntry)
    a.frame < b.frame && return true
    a.frame > b.frame && return false
    return a.id < b.id
end

function _heapsort_index!(entries::Vector{IndexEntry})
    n = length(entries)
    n <= 1 && return entries

    # Build max-heap
    for i in div(n, 2):-1:1
        _sift_down!(entries, i, n)
    end

    # Extract elements
    for i in n:-1:2
        entries[1], entries[i] = entries[i], entries[1]
        _sift_down!(entries, 1, i - 1)
    end
    return entries
end

function _sift_down!(entries::Vector{IndexEntry}, root::Int, n::Int)
    while true
        child = 2 * root
        child > n && break
        # Pick the larger child
        if child + 1 <= n && _index_less(entries[child], entries[child + 1])
            child += 1
        end
        if _index_less(entries[root], entries[child])
            entries[root], entries[child] = entries[child], entries[root]
            root = child
        else
            break
        end
    end
end

"""
    flush(f::GSDFile)

Flush buffered data and index entries to disk. Follows the sequence:
1. Write data bytes at file end
2. Expand namelist if needed (relocate to EOF)
3. fsync
4. Expand index if needed (relocate to EOF)
5. Sort and write index entries
6. fsync

Chunks of a frame can be read once the frame is complete: index entries of the current
frame stay in the buffer until `end_frame!(f)` and a later `flush(f)` or `close(f)`.
"""
function Base.flush(f::GSDFile)
    f.is_open || throw(ArgumentError("file is closed"))
    f.mode in ("w", "x", "a", "r+") || return

    wb = f._write_buffer
    isempty(wb.data) && isempty(wb.entries) && return

    # 1. Write buffered data to file
    if !isempty(wb.data)
        seek(f.io, f._file_end)
        write(f.io, wb.data)
        f._file_end += length(wb.data)
        empty!(wb.data)
    end

    # 2. Flush namelist if it grew
    _flush_namelist!(f)

    # 3. fsync after data + namelist
    _fsync(f.io)

    # 4. Write index entries of completed frames. `find_chunk` needs the index sorted by
    # (frame, id), so the entries of a frame must not be split over two flushes.
    entries = filter(e -> e.frame < wb.current_frame, wb.entries)
    filter!(e -> e.frame >= wb.current_frame, wb.entries)
    if !isempty(entries)
        # Sort buffered entries
        _heapsort_index!(entries)

        # Expand index if needed
        n_existing = length(f.index)
        n_new = length(entries)
        n_total = n_existing + n_new
        if n_total > f.header.index_allocated_entries
            _expand_index!(f, n_total)
        end

        # Write new entries after existing ones
        entry_offset = f.header.index_location + n_existing * 32
        seek(f.io, entry_offset)
        for e in entries
            write(f.io, e.frame)
            write(f.io, e.N)
            write(f.io, e.location)
            write(f.io, e.M)
            write(f.io, e.id)
            write(f.io, e.type_id)
            write(f.io, e.flags)
        end

        # Write sentinel if there's room
        sentinel_pos = entry_offset + n_new * 32
        if n_total < f.header.index_allocated_entries
            seek(f.io, sentinel_pos)
            # Write a zero location to mark end
            write(f.io, UInt64(0))  # frame
            write(f.io, UInt64(0))  # N
            write(f.io, Int64(0))   # location = 0 (sentinel)
            write(f.io, UInt32(0))  # M
            write(f.io, UInt16(0))  # id
            write(f.io, UInt8(0))   # type_id
            write(f.io, UInt8(0))   # flags
        end

        # Update in-memory index
        append!(f.index, entries)

        # 6. fsync
        _fsync(f.io)
    end

    nothing
end

function _flush_namelist!(f::GSDFile)
    # Check if we need to write/expand the namelist
    # Serialize current namelist in v2 format
    namelist_bytes = _serialize_namelist_v2(f.names)
    allocated_bytes = Int(f.header.namelist_allocated_entries) * 64

    if length(namelist_bytes) > allocated_bytes
        # Need to expand: double until sufficient
        new_allocated = f.header.namelist_allocated_entries
        while Int(new_allocated) * 64 < length(namelist_bytes)
            new_allocated *= 2
        end

        # Write new namelist at file end
        new_location = f._file_end
        seek(f.io, new_location)
        new_total = Int(new_allocated) * 64
        padded = zeros(UInt8, new_total)
        padded[1:length(namelist_bytes)] .= namelist_bytes
        write(f.io, padded)
        f._file_end += new_total

        # Update header
        f.header = GSDHeader(
            f.header.magic, f.header.index_location, f.header.index_allocated_entries,
            UInt64(new_location), new_allocated,
            f.header.schema_version, f.header.gsd_version,
            f.header.application, f.header.schema, f.header.reserved
        )
        write_header(f.io, f.header)
        _fsync(f.io)
    else
        # Write namelist in place
        seek(f.io, f.header.namelist_location)
        padded = zeros(UInt8, allocated_bytes)
        padded[1:length(namelist_bytes)] .= namelist_bytes
        write(f.io, padded)
    end
end

function _serialize_namelist_v2(names::Vector{String})
    io = IOBuffer()
    for name in names
        write(io, codeunits(name))
        write(io, UInt8(0))  # null terminator
    end
    return take!(io)
end

function _expand_index!(f::GSDFile, min_entries::Int)
    new_allocated = f.header.index_allocated_entries
    while new_allocated < min_entries
        new_allocated *= 2
    end

    # Write existing index entries at file end
    new_location = f._file_end
    seek(f.io, new_location)

    for e in f.index
        write(f.io, e.frame)
        write(f.io, e.N)
        write(f.io, e.location)
        write(f.io, e.M)
        write(f.io, e.id)
        write(f.io, e.type_id)
        write(f.io, e.flags)
    end

    # Zero out remaining allocated space
    remaining = Int(new_allocated) - length(f.index)
    write(f.io, zeros(UInt8, remaining * 32))

    f._file_end = new_location + Int(new_allocated) * 32

    # Update header
    f.header = GSDHeader(
        f.header.magic, UInt64(new_location), new_allocated,
        f.header.namelist_location, f.header.namelist_allocated_entries,
        f.header.schema_version, f.header.gsd_version,
        f.header.application, f.header.schema, f.header.reserved
    )
    write_header(f.io, f.header)
    _fsync(f.io)
end

function _fsync(io::IO)
    Base.flush(io)
    if io isa IOStream
        fd = Base.fd(io)
        ccall(:fsync, Cint, (Cint,), fd)
    end
end

# Create mode ("w" or "x")
function _create_gsd_file(path::AbstractString, exclusive::Bool,
                          application::AbstractString,
                          schema::AbstractString,
                          schema_version::Tuple{Int,Int})
    if exclusive && isfile(path)
        throw(ArgumentError("file already exists: $path"))
    end

    io = open(path, "w+")
    try
        sv = UInt32((schema_version[1] << 16) | schema_version[2])
        gv = UInt32((2 << 16) | 1)  # GSD v2.1

        index_location = UInt64(256)
        index_allocated = UInt64(GSD_INITIAL_INDEX_SIZE)
        namelist_location = UInt64(256 + GSD_INITIAL_INDEX_SIZE * 32)
        namelist_allocated = UInt64(div(GSD_INITIAL_NAME_BUFFER_SIZE, 64))

        hdr = GSDHeader(GSD_MAGIC, index_location, index_allocated,
                        namelist_location, namelist_allocated,
                        sv, gv, String(application), String(schema),
                        zeros(UInt8, 80))

        # Write header
        write_header(io, hdr)

        # Write empty index (all zeros = sentinel at position 0)
        seek(io, index_location)
        write(io, zeros(UInt8, GSD_INITIAL_INDEX_SIZE * 32))

        # Write empty namelist
        seek(io, namelist_location)
        write(io, zeros(UInt8, GSD_INITIAL_NAME_BUFFER_SIZE))

        _fsync(io)

        file_end = Int64(namelist_location + GSD_INITIAL_NAME_BUFFER_SIZE)
        mode = exclusive ? "x" : "w"
        wb = WriteBuffer()

        return GSDFile(io, String(path), mode, hdr, IndexEntry[], String[],
                       Dict{String,UInt16}(), true, wb, file_end, 1024 * 1024)
    catch
        close(io)
        rethrow()
    end
end

# Open existing for append ("a") or read-write ("r+")
function _open_existing_for_write(path::AbstractString, mode::AbstractString)
    io = open(path, "r+")
    try
        hdr = read_header(io)
        names, name_to_id = read_namelist(io, hdr.namelist_location,
                                          hdr.namelist_allocated_entries,
                                          hdr.gsd_version)
        index = read_index(io, hdr.index_location, hdr.index_allocated_entries)
        file_end = _get_file_end(io)
        wb = WriteBuffer()
        wb.current_frame = UInt64(count_frames(index))
        return GSDFile(io, String(path), mode, hdr, index, names, name_to_id,
                       true, wb, file_end, 1024 * 1024)
    catch
        close(io)
        rethrow()
    end
end

"""
    truncate!(f::GSDFile)

Reinitialize the file, preserving application, schema, and schema_version metadata.
All frames and chunk data are removed.
"""
function truncate!(f::GSDFile)
    f.is_open || throw(ArgumentError("file is closed"))
    f.mode in ("w", "x", "a", "r+") || throw(ArgumentError("file not opened for writing"))

    # Flush any pending data first
    if f._write_buffer !== nothing && (!isempty(f._write_buffer.data) || !isempty(f._write_buffer.entries))
        flush(f)
    end

    app = f.header.application
    sch = f.header.schema
    sv = f.header.schema_version
    gv = UInt32((2 << 16) | 1)  # always write v2.1

    # Truncate the file
    truncate(f.io, 0)

    index_location = UInt64(256)
    index_allocated = UInt64(GSD_INITIAL_INDEX_SIZE)
    namelist_location = UInt64(256 + GSD_INITIAL_INDEX_SIZE * 32)
    namelist_allocated = UInt64(div(GSD_INITIAL_NAME_BUFFER_SIZE, 64))

    hdr = GSDHeader(GSD_MAGIC, index_location, index_allocated,
                    namelist_location, namelist_allocated,
                    sv, gv, app, sch, zeros(UInt8, 80))

    write_header(f.io, hdr)
    seek(f.io, index_location)
    write(f.io, zeros(UInt8, GSD_INITIAL_INDEX_SIZE * 32))
    seek(f.io, namelist_location)
    write(f.io, zeros(UInt8, GSD_INITIAL_NAME_BUFFER_SIZE))
    _fsync(f.io)

    f.header = hdr
    empty!(f.index)
    empty!(f.names)
    empty!(f.name_to_id)
    f._file_end = Int64(namelist_location + GSD_INITIAL_NAME_BUFFER_SIZE)
    f._write_buffer = WriteBuffer()
    nothing
end

"""
    upgrade!(f::GSDFile)

Upgrade a GSD file to version 2.1. Sorts the index, compacts the namelist to
v2 format, and updates the GSD version field.
"""
function upgrade!(f::GSDFile)
    f.is_open || throw(ArgumentError("file is closed"))
    f.mode in ("a", "r+") || throw(ArgumentError("file must be opened in append or read-write mode"))

    # Sort the full index by (frame, id)
    sort!(f.index, lt=_index_less)

    # Rewrite index sorted
    seek(f.io, f.header.index_location)
    for e in f.index
        write(f.io, e.frame)
        write(f.io, e.N)
        write(f.io, e.location)
        write(f.io, e.M)
        write(f.io, e.id)
        write(f.io, e.type_id)
        write(f.io, e.flags)
    end
    # Write sentinel
    if length(f.index) < f.header.index_allocated_entries
        write(f.io, zeros(UInt8, 32))
    end

    # Compact namelist to v2 format
    namelist_bytes = _serialize_namelist_v2(f.names)
    allocated_bytes = Int(f.header.namelist_allocated_entries) * 64
    seek(f.io, f.header.namelist_location)
    padded = zeros(UInt8, allocated_bytes)
    if length(namelist_bytes) <= allocated_bytes
        padded[1:length(namelist_bytes)] .= namelist_bytes
    end
    write(f.io, padded)

    # Update version to 2.1
    gv = UInt32((2 << 16) | 1)
    f.header = GSDHeader(
        f.header.magic, f.header.index_location, f.header.index_allocated_entries,
        f.header.namelist_location, f.header.namelist_allocated_entries,
        f.header.schema_version, gv,
        f.header.application, f.header.schema, f.header.reserved
    )
    write_header(f.io, f.header)
    _fsync(f.io)
    nothing
end
