"""
    read_index(io, location, n_allocated) -> Vector{IndexEntry}

Read index entries starting at `location`. Stops at the first sentinel entry
(one with `location == 0`). Unused allocated slots after the sentinel are ignored.
"""
function read_index(io::IO, location::UInt64, n_allocated::UInt64)
    seek(io, location)
    entries = IndexEntry[]
    for _ in 1:n_allocated
        frame = read(io, UInt64)
        N = read(io, UInt64)
        loc = read(io, Int64)
        M = read(io, UInt32)
        id = read(io, UInt16)
        type_id = read(io, UInt8)
        flags = read(io, UInt8)
        loc == 0 && break
        push!(entries, IndexEntry(frame, N, loc, M, id, type_id, flags))
    end
    return entries
end

"""
    validate_entry(entry, n_names, filesize) -> Bool

Check that an index entry is valid: flags==0, type_id in range [1,11],
id < n_names, and data fits within the file.
"""
function validate_entry(entry::IndexEntry, n_names::Int, filesize::Int64)
    entry.flags != 0 && return false
    entry.type_id < 1 || entry.type_id > 11 && return false
    !haskey(GSD_TYPE_SIZES, entry.type_id) && return false
    entry.id >= n_names && return false
    chunk_size = Int64(entry.N) * Int64(entry.M) * GSD_TYPE_SIZES[entry.type_id]
    entry.location + chunk_size > filesize && return false
    return true
end

"""
    find_chunk(index, frame, id, gsd_version) -> Union{IndexEntry, Nothing}

Find the index entry for the given `frame` and name `id`.

- **v2** (`gsd_version >= 0x00020000`): binary search on `(frame, id)`.
- **v1**: binary search for the frame range, then backward linear scan for `id`.
"""
function find_chunk(index::Vector{IndexEntry}, frame::UInt64, id::UInt16, gsd_version::UInt32)
    isempty(index) && return nothing

    if gsd_version >= 0x00020000
        # v2: index sorted by (frame, id), binary search for exact match
        lo, hi = 1, length(index)
        while lo <= hi
            mid = (lo + hi) >>> 1
            e = index[mid]
            if e.frame < frame || (e.frame == frame && e.id < id)
                lo = mid + 1
            elseif e.frame > frame || (e.frame == frame && e.id > id)
                hi = mid - 1
            else
                return e
            end
        end
        return nothing
    else
        # v1: frames monotonically increasing, within a frame entries are in write order
        # Binary search to find any entry in the target frame
        lo, hi = 1, length(index)
        frame_start = -1
        while lo <= hi
            mid = (lo + hi) >>> 1
            if index[mid].frame < frame
                lo = mid + 1
            elseif index[mid].frame > frame
                hi = mid - 1
            else
                frame_start = mid
                break
            end
        end
        frame_start == -1 && return nothing

        # Find the last entry in this frame
        frame_end = frame_start
        while frame_end < length(index) && index[frame_end + 1].frame == frame
            frame_end += 1
        end

        # Backward linear scan for id (last write wins)
        for i in frame_end:-1:frame_start
            if index[i].id == id
                return index[i]
            end
        end
        # Also check earlier entries in the frame range
        i = frame_start - 1
        while i >= 1 && index[i].frame == frame
            if index[i].id == id
                return index[i]
            end
            i -= 1
        end
        return nothing
    end
end

"""
    count_frames(index) -> Int

Return the number of frames in the index (max frame number + 1, or 0 if empty).
"""
function count_frames(index::Vector{IndexEntry})
    isempty(index) && return 0
    max_frame = UInt64(0)
    for e in index
        e.frame > max_frame && (max_frame = e.frame)
    end
    return Int(max_frame + 1)
end
