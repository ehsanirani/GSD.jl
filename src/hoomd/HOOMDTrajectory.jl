# HOOMD trajectory reader/writer

mutable struct HOOMDTrajectory
    gsd::GSDFile
    _schema_version::Tuple{Int,Int}
end

"""
    HOOMDTrajectory(path, [mode="r"]; kwargs...)

Open a HOOMD GSD trajectory file.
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
    if sv[1] < 1 || sv[1] >= 2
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

function _get_particles(frame::HOOMDFrame)
    N = _get_particle_count(frame)
    pd = ParticleData(N=N)

    types_raw = _read_chunk_or_fallback(frame, "particles/types")
    types_raw !== nothing && (pd.types = _decode_types(types_raw))

    for (field, name, default_fn) in [
        (:typeid,          "particles/typeid",          n -> zeros(UInt32, n)),
        (:mass,            "particles/mass",            n -> ones(Float32, n)),
        (:charge,          "particles/charge",          n -> zeros(Float32, n)),
        (:diameter,        "particles/diameter",        n -> ones(Float32, n)),
        (:body,            "particles/body",            n -> fill(Int32(-1), n)),
    ]
        data = _read_chunk_or_fallback(frame, name)
        data !== nothing && setfield!(pd, field, data)
    end

    for (field, name, dims) in [
        (:position,        "particles/position",        3),
        (:velocity,        "particles/velocity",        3),
        (:acceleration,    "particles/acceleration",    3),
        (:moment_inertia,  "particles/moment_inertia",  3),
        (:image,           "particles/image",           3),
        (:orientation,     "particles/orientation",     4),
        (:angmom,          "particles/angmom",          4),
    ]
        data = _read_chunk_or_fallback(frame, name)
        data !== nothing && setfield!(pd, field, data)
    end

    type_shapes_raw = _read_chunk_or_fallback(frame, "particles/type_shapes")
    if type_shapes_raw !== nothing
        pd.type_shapes = _decode_types(type_shapes_raw)
    end

    return pd
end

function _get_bond_section(frame::HOOMDFrame, prefix::String, M::Int)
    bd = BondData(N=0, M=M)
    N_data = _read_chunk_or_fallback(frame, "$prefix/N")
    N_data === nothing && return bd

    bd.N = UInt32(N_data)

    types_raw = _read_chunk_or_fallback(frame, "$prefix/types")
    types_raw !== nothing && (bd.types = _decode_types(types_raw))

    typeid = _read_chunk_or_fallback(frame, "$prefix/typeid")
    typeid !== nothing && (bd.typeid = typeid)

    group = _read_chunk_or_fallback(frame, "$prefix/group")
    group !== nothing && (bd.group = group)

    return bd
end

function _get_constraints(frame::HOOMDFrame)
    cd = ConstraintData(N=0)
    N_data = _read_chunk_or_fallback(frame, "constraints/N")
    N_data === nothing && return cd

    cd.N = UInt32(N_data)

    val = _read_chunk_or_fallback(frame, "constraints/value")
    val !== nothing && (cd.value = val)

    grp = _read_chunk_or_fallback(frame, "constraints/group")
    grp !== nothing && (cd.group = grp)

    return cd
end

function _get_log(frame::HOOMDFrame)
    f = frame.traj.gsd
    idx = frame.frame_idx
    log_names = find_chunk_names(f, "log/")
    result = Dict{String,Any}()
    for name in log_names
        key = name[5:end]  # strip "log/"
        data = _read_chunk_or_fallback(frame, name)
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

function validate(frame::HOOMDFrame)
    p = frame.particles
    N = Int(p.N)

    length(p.typeid) == N || error("typeid length $(length(p.typeid)) != N=$N")
    size(p.position) == (3, N) || error("position size $(size(p.position)) != (3, $N)")
    size(p.orientation) == (4, N) || error("orientation size $(size(p.orientation)) != (4, $N)")
    size(p.velocity) == (3, N) || error("velocity size $(size(p.velocity)) != (3, $N)")
    length(p.mass) == N || error("mass length $(length(p.mass)) != N=$N")
    length(p.charge) == N || error("charge length $(length(p.charge)) != N=$N")
    length(p.diameter) == N || error("diameter length $(length(p.diameter)) != N=$N")
    length(p.body) == N || error("body length $(length(p.body)) != N=$N")

    for (section, name) in [(frame.bonds, "bonds"), (frame.angles, "angles"),
                             (frame.dihedrals, "dihedrals"), (frame.impropers, "impropers"),
                             (frame.pairs, "pairs")]
        sN = Int(section.N)
        if sN > 0
            length(section.typeid) == sN || error("$name typeid length != N")
            size(section.group, 2) == sN || error("$name group columns != N")
        end
    end

    cfg = frame.configuration
    length(cfg.box) == 6 || error("box must have 6 elements")

    return true
end

# --- read_log utility ---

"""
    read_log(path; scalar_only=false, pattern="")

Read all `log/*` and `configuration/step` chunks across all frames into a
`Dict{String, Vector}`. Each key maps to a vector of values, one per frame.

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
            first_data = _read_chunk_or_fallback(traj[1], name)
            first_data === nothing && continue

            if scalar_only
                # Skip non-scalar quantities
                if !(first_data isa Number)
                    continue
                end
            end

            values = Vector{Any}(undef, n)
            for i in 1:n
                data = _read_chunk_or_fallback(traj[i], name)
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
    append!(traj::HOOMDTrajectory, frame_data::HOOMDFrame)

Append a frame to the trajectory. Only writes chunks that differ from frame 0
(delta compression). Frame 0 is always written in full.
"""
function Base.append!(traj::HOOMDTrajectory, frame_data)
    gsd = traj.gsd
    is_frame_zero = (nframes(gsd) == 0)

    if frame_data isa HOOMDFrame
        _write_hoomd_frame_from_frame(traj, frame_data, is_frame_zero)
    else
        error("unsupported frame type: $(typeof(frame_data))")
    end
end

function _write_hoomd_frame_from_frame(traj::HOOMDTrajectory, src::HOOMDFrame, is_frame_zero::Bool)
    gsd = traj.gsd

    # Read source data
    cfg = src.configuration
    particles = src.particles
    bonds = src.bonds
    angles = src.angles
    dihedrals = src.dihedrals
    impropers = src.impropers
    constraints = src.constraints
    pairs = src.pairs
    log_data = src.log
    state_data = src.state

    _write_hoomd_data(traj, cfg, particles, bonds, angles, dihedrals, impropers,
                      constraints, pairs, log_data, state_data, is_frame_zero)
end

function _write_hoomd_data(traj, cfg, particles, bonds, angles, dihedrals, impropers,
                           constraints, pairs, log_data, state_data, is_frame_zero)
    gsd = traj.gsd

    # Configuration
    write_chunk(gsd, "configuration/step", cfg.step)
    if is_frame_zero
        write_chunk(gsd, "configuration/dimensions", cfg.dimensions)
        write_chunk(gsd, "configuration/box", cfg.box)
    else
        _write_if_different_vec(gsd, "configuration/box", cfg.box, Float32[1,1,1,0,0,0])
    end

    # Particles
    N = particles.N
    if is_frame_zero
        write_chunk(gsd, "particles/N", N)
        write_chunk(gsd, "particles/types", _encode_type_names(particles.types))
        _write_vec(gsd, "particles/typeid", particles.typeid)
        _write_mat(gsd, "particles/position", particles.position)
        _write_mat_if_different(gsd, "particles/orientation", particles.orientation, _default_orientation(N))
        _write_mat_if_different(gsd, "particles/velocity", particles.velocity, zeros(Float32, 3, N))
        _write_mat_if_different(gsd, "particles/acceleration", particles.acceleration, zeros(Float32, 3, N))
        _write_vec_if_different(gsd, "particles/mass", particles.mass, ones(Float32, N))
        _write_vec_if_different(gsd, "particles/charge", particles.charge, zeros(Float32, N))
        _write_vec_if_different(gsd, "particles/diameter", particles.diameter, ones(Float32, N))
        _write_vec_if_different(gsd, "particles/body", particles.body, fill(Int32(-1), N))
        _write_mat_if_different(gsd, "particles/moment_inertia", particles.moment_inertia, zeros(Float32, 3, N))
        _write_mat_if_different(gsd, "particles/angmom", particles.angmom, zeros(Float32, 4, N))
        _write_mat_if_different(gsd, "particles/image", particles.image, zeros(Int32, 3, N))
        if !isempty(particles.type_shapes)
            write_chunk(gsd, "particles/type_shapes", _encode_type_names(particles.type_shapes))
        end
    else
        # Delta compression: only write changed data
        _write_mat(gsd, "particles/position", particles.position)
    end

    # Bond-like sections
    _write_bond_section(gsd, "bonds", bonds, is_frame_zero)
    _write_bond_section(gsd, "angles", angles, is_frame_zero)
    _write_bond_section(gsd, "dihedrals", dihedrals, is_frame_zero)
    _write_bond_section(gsd, "impropers", impropers, is_frame_zero)
    _write_bond_section(gsd, "pairs", pairs, is_frame_zero)

    # Constraints
    if is_frame_zero && constraints.N > 0
        write_chunk(gsd, "constraints/N", constraints.N)
        write_chunk(gsd, "constraints/value", constraints.value)
        _write_mat(gsd, "constraints/group", constraints.group)
    end

    # Log data
    for (key, val) in log_data
        name = startswith(key, "log/") ? key : "log/$key"
        write_chunk(gsd, name, val)
    end

    # State data
    for (key, val) in state_data
        name = startswith(key, "state/") ? key : "state/$key"
        write_chunk(gsd, name, val)
    end

    end_frame!(gsd)
    if is_frame_zero
        flush(gsd)
    end
end

function _default_orientation(N)
    ori = zeros(Float32, 4, N)
    for i in 1:N
        ori[1, i] = 1.0f0
    end
    return ori
end

function _write_vec(gsd, name, data)
    isempty(data) && return
    write_chunk(gsd, name, data)
end

function _write_mat(gsd, name, data)
    length(data) == 0 && return
    write_chunk(gsd, name, data)
end

function _write_vec_if_different(gsd, name, data, default)
    data == default && return
    write_chunk(gsd, name, data)
end

function _write_mat_if_different(gsd, name, data, default)
    data == default && return
    write_chunk(gsd, name, data)
end

function _write_if_different_vec(gsd, name, data, default)
    data == default && return
    write_chunk(gsd, name, data)
end

function _write_bond_section(gsd, prefix, bd, is_frame_zero)
    is_frame_zero || return
    bd.N > 0 || return
    write_chunk(gsd, "$prefix/N", bd.N)
    if !isempty(bd.types)
        write_chunk(gsd, "$prefix/types", _encode_type_names(bd.types))
    end
    _write_vec(gsd, "$prefix/typeid", bd.typeid)
    _write_mat(gsd, "$prefix/group", bd.group)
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
