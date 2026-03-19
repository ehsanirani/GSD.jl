"""
    read_namelist(io, location, n_entries, gsd_version) -> (names, name_to_id)

Read the namelist block. Returns a `Vector{String}` of names and a
`Dict{String,UInt16}` mapping each name to its 0-based index.

- **v2** (`gsd_version >= 0x00020000`): names are variable-length null-terminated
  strings packed contiguously in `n_entries * 64` bytes.
- **v1**: each name occupies a fixed 64-byte slot, null-padded.
"""
function read_namelist(io::IO, location::UInt64, n_entries::UInt64, gsd_version::UInt32)
    seek(io, location)
    total_bytes = Int(n_entries) * 64
    raw = read(io, total_bytes)

    names = String[]
    if gsd_version >= 0x00020000
        # v2: null-terminated strings concatenated together
        i = 1
        while i <= length(raw)
            # Find next null byte
            j = findnext(==(0x00), raw, i)
            if j === nothing
                break
            end
            if j > i
                push!(names, String(raw[i:j-1]))
            end
            i = j + 1
        end
    else
        # v1: fixed 64-byte slots
        for slot in 0:Int(n_entries)-1
            offset = slot * 64
            chunk = raw[offset+1:offset+64]
            idx = findfirst(==(0x00), chunk)
            if idx === nothing
                s = String(chunk)
            elseif idx == 1
                # Empty slot — no more names
                break
            else
                s = String(chunk[1:idx-1])
            end
            push!(names, s)
        end
    end

    name_to_id = Dict{String,UInt16}()
    for (i, name) in enumerate(names)
        name_to_id[name] = UInt16(i - 1)  # 0-based
    end

    return (names, name_to_id)
end
