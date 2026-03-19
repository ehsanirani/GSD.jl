module GSD

include("types.jl")
include("header.jl")
include("namelist.jl")
include("index.jl")

export GSDError, InvalidGSDFile, GSDVersionError, GSDCorruptError, GSDNamelistFull
export IndexEntry, gsd_type_code
export GSD_MAGIC, GSD_TYPE_MAP, GSD_TYPE_SIZES, GSD_CHARACTER_TYPE
export GSDHeader, read_header
export read_namelist
export read_index, validate_entry, find_chunk, count_frames

end # module GSD
