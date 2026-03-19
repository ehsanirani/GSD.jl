module GSD

include("types.jl")
include("header.jl")
include("namelist.jl")
include("index.jl")
include("file.jl")
include("write.jl")

export GSDError, InvalidGSDFile, GSDVersionError, GSDCorruptError, GSDNamelistFull
export IndexEntry, gsd_type_code
export GSD_MAGIC, GSD_TYPE_MAP, GSD_TYPE_SIZES, GSD_CHARACTER_TYPE
export GSDHeader, read_header
export read_namelist
export read_index, validate_entry, find_chunk, count_frames
export GSDFile, read_chunk, chunk_exists, find_chunk_names, nframes
export schema, schema_version, application, gsd_version
export write_chunk, end_frame!, write_header
export truncate!, upgrade!

end # module GSD
