# HOOMD trajectory reader/writer

mutable struct HOOMDTrajectory
    gsd::GSDFile
    _schema_version::Tuple{Int,Int}
    # Frame 0, cached when appending, and the write buffer it belongs to
    _first::Union{Nothing,Tuple{WriteBuffer,HOOMDSnapshot}}
end

HOOMDTrajectory(gsd::GSDFile, sv::Tuple{Int,Int}) = HOOMDTrajectory(gsd, sv, nothing)

"""
    HOOMDTrajectory(path, [mode="r"]; kwargs...)

Open a HOOMD GSD trajectory file (schema version 1.x or 2.x).

Schema 2.x files may store double precision. Frames hold `Float32` data, so such values
are rounded, also when a frame is copied with `append!`. Use `read_chunk(traj.gsd, ...)`
for the stored values.
"""
function HOOMDTrajectory(path::AbstractString, mode::AbstractString="r"; kwargs...)
    if mode in ("w", "x")
        gsd = GSDFile(path, mode;
                       application=get(kwargs, :application, "GSD.jl"),
                       schema="hoomd",
                       schema_version=get(kwargs, :schema_version, (1, 4)))
        sv = schema_version(gsd)
        return HOOMDTrajectory(gsd, sv)
    end

    gsd = GSDFile(path, mode)
    if schema(gsd) != "hoomd"
        close(gsd)
        throw(InvalidGSDFile("not a HOOMD GSD file (schema: \"$(schema(gsd))\")"))
    end
    sv = schema_version(gsd)
    if sv[1] < 1 || sv[1] >= 3
        close(gsd)
        throw(GSDVersionError("unsupported HOOMD schema version: $(sv[1]).$(sv[2])"))
    end
    HOOMDTrajectory(gsd, sv)
end

Base.length(t::HOOMDTrajectory) = nframes(t.gsd)
Base.isopen(t::HOOMDTrajectory) = isopen(t.gsd)
Base.close(t::HOOMDTrajectory) = close(t.gsd)

function Base.open(func::Function, ::Type{HOOMDTrajectory}, path::AbstractString, mode::AbstractString="r"; kwargs...)
    t = HOOMDTrajectory(path, mode; kwargs...)
    try
        return func(t)
    finally
        close(t)
    end
end

# --- HOOMDFrame ---

struct HOOMDFrame
    traj::HOOMDTrajectory
    frame_idx::Int  # 0-based
end

function Base.getindex(t::HOOMDTrajectory, i::Integer)
    n = length(t)
    # 1-based indexing
    (i < 1 || i > n) && throw(BoundsError(t, i))
    HOOMDFrame(t, i - 1)  # store as 0-based
end

function Base.getindex(t::HOOMDTrajectory, r::AbstractRange)
    HOOMDTrajectoryView(t, collect(r))
end

Base.firstindex(t::HOOMDTrajectory) = 1
Base.lastindex(t::HOOMDTrajectory) = length(t)

function Base.iterate(t::HOOMDTrajectory, state=1)
    state > length(t) && return nothing
    return (t[state], state + 1)
end

Base.eltype(::Type{HOOMDTrajectory}) = HOOMDFrame
Base.keys(t::HOOMDTrajectory) = 1:length(t)

# --- HOOMDTrajectoryView ---

struct HOOMDTrajectoryView
    traj::HOOMDTrajectory
    indices::Vector{Int}  # 1-based indices into the trajectory
end

Base.length(v::HOOMDTrajectoryView) = length(v.indices)

function Base.getindex(v::HOOMDTrajectoryView, i::Integer)
    (i < 1 || i > length(v)) && throw(BoundsError(v, i))
    v.traj[v.indices[i]]
end

function Base.getindex(v::HOOMDTrajectoryView, r::AbstractRange)
    HOOMDTrajectoryView(v.traj, v.indices[r])
end

Base.firstindex(v::HOOMDTrajectoryView) = 1
Base.lastindex(v::HOOMDTrajectoryView) = length(v)

function Base.iterate(v::HOOMDTrajectoryView, state=1)
    state > length(v) && return nothing
    return (v[state], state + 1)
end

Base.eltype(::Type{HOOMDTrajectoryView}) = HOOMDFrame

# --- Frame data access with frame-0 fallback ---

function _read_chunk_or_fallback(frame::HOOMDFrame, name::String)
    f = frame.traj.gsd
    idx = frame.frame_idx
    if chunk_exists(f, idx, name)
        return read_chunk(f, idx, name)
    elseif idx > 0 && chunk_exists(f, 0, name)
        return read_chunk(f, 0, name)
    end
    return nothing
end

function _read_chunk_direct(frame::HOOMDFrame, name::String)
    f = frame.traj.gsd
    idx = frame.frame_idx
    chunk_exists(f, idx, name) || return nothing
    return read_chunk(f, idx, name)
end

# --- Property access on HOOMDFrame ---

function _get_configuration(frame::HOOMDFrame)
    cfg = ConfigurationData()

    step = _read_chunk_or_fallback(frame, "configuration/step")
    step !== nothing && (cfg.step = UInt64(step))

    dims = _read_chunk_or_fallback(frame, "configuration/dimensions")
    dims !== nothing && (cfg.dimensions = UInt8(dims))

    box = _read_chunk_or_fallback(frame, "configuration/box")
    if box !== nothing
        cfg.box = box isa Vector{Float32} ? box : vec(Float32.(box))
        # Auto-set dimensions if Lz == 0 and dimensions not explicitly set
        if dims === nothing && cfg.box[3] == 0
            cfg.dimensions = UInt8(2)
        end
    end

    return cfg
end

function _get_particle_count(frame::HOOMDFrame)
    N_data = _read_chunk_or_fallback(frame, "particles/N")
    N_data === nothing && return UInt32(0)
    return UInt32(N_data)
end

# Per-item arrays are inherited from frame 0 only if it holds the same number of items.
# Otherwise `data` keeps its defaults.
function _read_items!(data, frame::HOOMDFrame, prefix::String, fields)
    N0 = something(_read_chunk_direct(HOOMDFrame(frame.traj, 0), "$prefix/N"), 0)
    read = N0 == data.N ? _read_chunk_or_fallback : _read_chunk_direct
    for field in fields
        chunk = read(frame, "$prefix/$field")
        chunk === nothing && continue
        # read_chunk returns a scalar for a single value
        setproperty!(data, field, chunk isa Number ? [chunk] : chunk)
    end
    return data
end

function _get_particles(frame::HOOMDFrame)
    pd = ParticleData(N=_get_particle_count(frame))

    types_raw = _read_chunk_or_fallback(frame, "particles/types")
    types_raw !== nothing && (pd.types = _decode_types(types_raw))

    _read_items!(pd, frame, "particles",
                 (:typeid, :position, :orientation, :velocity, :acceleration, :mass, :charge,
                  :diameter, :body, :moment_inertia, :angmom, :image))

    type_shapes_raw = _read_chunk_or_fallback(frame, "particles/type_shapes")
    if type_shapes_raw !== nothing
        pd.type_shapes = _decode_types(type_shapes_raw)
    end

    return pd
end

function _get_bond_section(frame::HOOMDFrame, prefix::String, M::Int)
    N = something(_read_chunk_or_fallback(frame, "$prefix/N"), 0)
    bd = BondData(; N, M)

    types_raw = _read_chunk_or_fallback(frame, "$prefix/types")
    types_raw !== nothing && (bd.types = _decode_types(types_raw))

    return _read_items!(bd, frame, prefix, (:typeid, :group))
end

function _get_constraints(frame::HOOMDFrame)
    N = something(_read_chunk_or_fallback(frame, "constraints/N"), 0)
    return _read_items!(ConstraintData(; N), frame, "constraints", (:value, :group))
end

# Logs with one value per item are named after their section, e.g. "log/particles/energy"
const _ITEM_LOG = r"^log/(particles|bonds|angles|dihedrals|impropers|constraints|pairs)/"

"""
Read a log chunk of this frame or of frame 0, or return `nothing`. `read_chunk` returns a
scalar for a single value. Here, a per-item log of a section with one item is a vector, as
it is for any other number of items.
"""
function _read_log_chunk(frame::HOOMDFrame, name::String)
    stored = chunk_exists(frame.traj.gsd, frame.frame_idx, name)
    # The item count must come from the frame that holds the chunk
    source = stored ? frame : HOOMDFrame(frame.traj, 0)
    data = _read_chunk_direct(source, name)
    data isa Number || return data
    m = match(_ITEM_LOG, name)
    m === nothing && return data
    return _read_chunk_or_fallback(source, "$(m[1])/N") == 1 ? [data] : data
end

function _get_log(frame::HOOMDFrame)
    f = frame.traj.gsd
    idx = frame.frame_idx
    log_names = find_chunk_names(f, "log/")
    result = Dict{String,Any}()
    for name in log_names
        key = name[5:end]  # strip "log/"
        data = _read_log_chunk(frame, name)
        data !== nothing && (result[key] = data)
    end
    return result
end

function _get_state(frame::HOOMDFrame)
    f = frame.traj.gsd
    state_names = find_chunk_names(f, "state/")
    result = Dict{String,Any}()
    for name in state_names
        key = name[7:end]  # strip "state/"
        data = _read_chunk_or_fallback(frame, name)
        data !== nothing && (result[key] = data)
    end
    return result
end

# Property access
function Base.getproperty(frame::HOOMDFrame, sym::Symbol)
    sym === :traj && return getfield(frame, :traj)
    sym === :frame_idx && return getfield(frame, :frame_idx)
    sym === :configuration && return _get_configuration(frame)
    sym === :particles && return _get_particles(frame)
    sym === :bonds && return _get_bond_section(frame, "bonds", 2)
    sym === :angles && return _get_bond_section(frame, "angles", 3)
    sym === :dihedrals && return _get_bond_section(frame, "dihedrals", 4)
    sym === :impropers && return _get_bond_section(frame, "impropers", 4)
    sym === :constraints && return _get_constraints(frame)
    sym === :pairs && return _get_bond_section(frame, "pairs", 2)
    sym === :log && return _get_log(frame)
    sym === :state && return _get_state(frame)
    error("type HOOMDFrame has no property $sym")
end

function Base.propertynames(::HOOMDFrame)
    (:configuration, :particles, :bonds, :angles, :dihedrals, :impropers,
     :constraints, :pairs, :log, :state)
end

# --- validate ---

function validate(frame::Union{HOOMDFrame,HOOMDSnapshot})
    n_particles = _item_count(frame.particles)

    for section in _SECTIONS
        data = getproperty(frame, section)
        N = _item_count(data)
        default = _default_section(section, N)

        for field in fieldnames(typeof(data))
            value = getfield(data, field)
            value isa Union{Number,Vector{String}} && continue
            expected = size(getfield(default, field))
            size(value) == expected ||
                error("$section/$field has size $(size(value)), expected $expected for N=$N")
        end

        if hasfield(typeof(data), :typeid) && !isempty(data.types)
            all(<(length(data.types)), data.typeid) ||
                error("$section/typeid must be 0-based and less than length(types)=$(length(data.types))")
        end
        if hasfield(typeof(data), :group)
            all(<(n_particles), data.group) ||
                error("$section/group must hold 0-based particle indices less than N=$n_particles")
        end
    end

    for (section, entries) in (("log", frame.log), ("state", frame.state)), (key, val) in entries
        val isa Vector{String} && continue
        val isa Union{Number,AbstractVector,AbstractMatrix} && haskey(_JULIA_TO_GSD, eltype(val)) ||
            error("$section entry \"$key\" has a type that GSD cannot store: $(typeof(val))")
    end

    return true
end

# --- read_log utility ---

"""
    read_log(path; scalar_only=false, pattern="")

Read all `log/*` and `configuration/step` chunks across all frames into a
`Dict{String, Vector}`. Each key maps to a vector of values, one per frame.
Values have the same type as in `frame.log`: a per-item log (`log/particles/*`,
`log/bonds/*`, ...) is a vector also in frames with one item.

- `scalar_only=true`: only include scalar quantities
- `pattern`: glob-like filter on log key names (supports `*` wildcard)
"""
function read_log(path::AbstractString; scalar_only::Bool=false, pattern::AbstractString="")
    open(HOOMDTrajectory, path, "r") do traj
        n = length(traj)
        f = traj.gsd

        # Find all log/ chunk names
        log_names = find_chunk_names(f, "log/")

        # Apply pattern filter
        if !isempty(pattern)
            regex = Regex("^" * replace(replace(pattern, "*" => ".*"), "?" => ".") * "\$")
            log_names = filter(n -> occursin(regex, n[5:end]), log_names)
        end

        result = Dict{String,Vector}()

        # Always include configuration/step
        steps = Vector{UInt64}(undef, n)
        for i in 1:n
            frame = traj[i]
            step_val = _read_chunk_or_fallback(frame, "configuration/step")
            steps[i] = step_val === nothing ? UInt64(0) : UInt64(step_val)
        end
        result["configuration/step"] = steps

        for name in log_names
            key = name  # keep full name
            # Read first frame to check type/shape
            first_data = _read_log_chunk(traj[1], name)
            first_data === nothing && continue

            if scalar_only
                # Skip non-scalar quantities
                if !(first_data isa Number)
                    continue
                end
            end

            values = Vector{Any}(undef, n)
            for i in 1:n
                data = _read_log_chunk(traj[i], name)
                values[i] = data
            end

            # Try to create a typed vector
            if all(v -> v isa Number, values)
                T = typeof(values[1])
                typed = Vector{T}(undef, n)
                for i in 1:n
                    typed[i] = T(values[i])
                end
                result[key] = typed
            else
                result[key] = values
            end
        end

        return result
    end
end

# --- HOOMD write ---

"""
    append!(traj::HOOMDTrajectory, frame)

Append a `HOOMDSnapshot` (data in memory) or a `HOOMDFrame` (a frame of another
trajectory) to the trajectory.

Only data that a reader cannot recover is stored: a chunk is written when it differs from
frame 0, or from the HOOMD default if frame 0 does not have it. Frame 0 always stores the
configuration, the particle count, types, type ids and positions. The step, `log` and
`state` are written in every frame.

A snapshot is checked with `validate` first.
"""
function Base.append!(traj::HOOMDTrajectory, frame::Union{HOOMDFrame,HOOMDSnapshot})
    gsd = traj.gsd
    gsd._write_buffer === nothing && throw(ArgumentError("file not opened for writing"))
    frame isa HOOMDSnapshot && validate(frame)

    first = _first_frame(traj)
    for section in _SECTIONS
        _write_section(gsd, section, getproperty(frame, section),
                       first === nothing ? nothing : getproperty(first, section))
    end
    for (prefix, entries) in (("log/", frame.log), ("state/", frame.state)), (key, val) in entries
        write_chunk(gsd, startswith(key, prefix) ? key : prefix * key, val)
    end

    end_frame!(gsd)
    first === nothing && flush(gsd)  # later frames are compared with frame 0 on disk
    return traj
end

"""Frame 0 as stored in the file, or `nothing` if it has not been written yet."""
function _first_frame(traj::HOOMDTrajectory)
    gsd = traj.gsd
    wb = gsd._write_buffer
    wb.current_frame == 0 && return nothing
    if traj._first === nothing || traj._first[1] !== wb  # truncate! starts a new buffer
        isempty(gsd.index) && flush(gsd)
        # Read through the open handle, whatever mode it was opened in
        reader = GSDFile(gsd.io, gsd.path, "r", gsd.header, gsd.index, gsd.names,
                         gsd.name_to_id, true, nothing, gsd._file_end, gsd.max_write_buffer_size)
        frame = HOOMDFrame(HOOMDTrajectory(reader, traj._schema_version), 0)
        traj._first = (wb, HOOMDSnapshot(; (s => getproperty(frame, s) for s in _SECTIONS)...))
    end
    return traj._first[2]
end

# Fields that frame 0 stores even if they have the default value
const _FRAME0_FIELDS = (:dimensions, :box, :N, :types, :typeid, :position, :group, :value)

function _write_section(gsd::GSDFile, section::Symbol, data, first)
    N = _item_count(data)
    N0 = first === nothing ? 0 : _item_count(first)
    # What a reader assumes for chunks that are in neither this frame nor frame 0
    default = first !== nothing && N == N0 ? first : _default_section(section, N)

    for field in fieldnames(typeof(data))
        name = "$section/$field"
        value = getfield(data, field)
        inherited = first !== nothing && chunk_exists(gsd, 0, name)
        unchanged = field === :N ? N == N0 :
                    isequal(value, getfield(inherited ? first : default, field))
        required = field === :step ||
                   (first === nothing && field in _FRAME0_FIELDS && !isempty(value) &&
                    (N > 0 || section in (:configuration, :particles)))
        unchanged && !required && continue

        write_chunk(gsd, name, value isa Vector{String} ? _encode_type_names(value) : value)
    end
end

"""
    extend!(traj::HOOMDTrajectory, iterable)

Append multiple frames to the trajectory from an iterable source.
"""
function extend!(traj::HOOMDTrajectory, iterable)
    for frame_data in iterable
        append!(traj, frame_data)
    end
end
