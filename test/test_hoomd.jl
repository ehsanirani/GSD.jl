@testset "HOOMD Schema" begin
    @testset "Data type constructors" begin
        cfg = ConfigurationData()
        @test cfg.step === UInt64(0)
        @test cfg.dimensions === UInt8(3)
        @test cfg.box == Float32[1, 1, 1, 0, 0, 0]

        pd = ParticleData(N=10)
        @test pd.N === UInt32(10)
        @test pd.types == ["A"]
        @test length(pd.typeid) == 10
        @test size(pd.position) == (3, 10)
        @test size(pd.orientation) == (4, 10)
        @test pd.orientation[1, 1] === 1.0f0  # default quat [1,0,0,0]
        @test all(pd.mass .== 1.0f0)
        @test all(pd.diameter .== 1.0f0)
        @test all(pd.body .== Int32(-1))

        bd = BondData(N=5, M=2)
        @test bd.N === UInt32(5)
        @test size(bd.group) == (2, 5)

        cd = ConstraintData(N=3)
        @test cd.N === UInt32(3)
        @test length(cd.value) == 3
        @test size(cd.group) == (2, 3)
    end

    @testset "Box matrix" begin
        box = Float32[10, 20, 30, 0, 0, 0]
        mat = box_matrix(box)
        @test mat[1,1] == 10.0
        @test mat[2,2] == 20.0
        @test mat[3,3] == 30.0
        @test mat[1,2] == 0.0
        @test mat[2,1] == 0.0

        # Triclinic
        box_tri = Float32[10, 20, 30, 0.5, 0.1, 0.2]
        mat_tri = box_matrix(box_tri)
        @test mat_tri[1,1] == 10.0
        @test mat_tri[1,2] ≈ 0.5 * 20.0
        @test mat_tri[1,3] ≈ 0.1 * 30.0
        @test mat_tri[2,3] ≈ 0.2 * 30.0
    end

    @testset "HOOMDTrajectory reader" begin
        open(HOOMDTrajectory, EXAMPLE_GSD, "r") do traj
            @test length(traj) == 101
            @test isopen(traj)

            # Access frame 1 (1-based)
            frame = traj[1]
            @test frame isa HOOMDFrame

            # Configuration
            cfg = frame.configuration
            @test cfg.step === UInt64(0)
            @test cfg.box[1] == 30.0f0
            @test cfg.box[2] == 30.0f0
            @test cfg.box[3] == 30.0f0
            @test cfg.dimensions === UInt8(3)

            # Particles
            p = frame.particles
            @test p.N === UInt32(116)
            @test length(p.types) == 11
            @test p.types[1] == "ApcAnchor"
            @test p.types[2] == "TCellAnchor"
            @test length(p.typeid) == 116
            @test size(p.position) == (3, 116)
            @test length(p.diameter) == 116

            # Bonds
            b = frame.bonds
            @test b.N === UInt32(20)
            @test length(b.types) == 5
            @test b.types[1] == "tether"
            @test size(b.group) == (2, 20)

            # Log data
            log = frame.log
            @test haskey(log, "particles/molecule_id")
            @test haskey(log, "particles/bound")
            mol_id = log["particles/molecule_id"]
            @test length(mol_id) == 116
        end
    end

    @testset "Frame-0 fallback" begin
        open(HOOMDTrajectory, EXAMPLE_GSD, "r") do traj
            # Frame 50 (1-based: 51) should inherit types from frame 0
            frame = traj[51]
            p = frame.particles
            @test p.N === UInt32(116)
            @test length(p.types) == 11  # inherited from frame 0
            @test p.types[1] == "ApcAnchor"
            @test size(p.position) == (3, 116)  # per-frame data

            # Bonds should also fall back to frame 0
            b = frame.bonds
            @test b.N === UInt32(20)
            @test length(b.types) == 5

            # Step should be frame-specific
            cfg = frame.configuration
            @test cfg.step === UInt64(5000)  # frame 50 = step 5000
        end
    end

    @testset "Iteration and slicing" begin
        open(HOOMDTrajectory, EXAMPLE_GSD, "r") do traj
            # Iteration
            count = 0
            for frame in traj
                count += 1
                count > 3 && break
            end
            @test count == 4  # got 4 frames before break

            # Slicing
            view = traj[1:5]
            @test view isa HOOMDTrajectoryView
            @test length(view) == 5
            @test view[1].configuration.step === UInt64(0)
            @test view[5].configuration.step === UInt64(400)

            # Sub-slicing
            subview = view[2:3]
            @test length(subview) == 2
            @test subview[1].configuration.step === UInt64(100)
        end
    end

    @testset "Validate" begin
        open(HOOMDTrajectory, EXAMPLE_GSD, "r") do traj
            @test validate(traj[1])
            @test validate(traj[51])
        end
    end

    @testset "read_log" begin
        result = read_log(EXAMPLE_GSD)
        @test haskey(result, "configuration/step")
        @test length(result["configuration/step"]) == 101
        @test result["configuration/step"][1] === UInt64(0)
        @test result["configuration/step"][2] === UInt64(100)
        @test result["configuration/step"][101] === UInt64(10000)

        @test haskey(result, "log/particles/bound")
        @test haskey(result, "log/particles/valency")
        @test haskey(result, "log/particles/bound_time")
        @test haskey(result, "log/particles/molecule_id")
    end

    @testset "Schema validation" begin
        # Create a non-HOOMD GSD file
        path = tempname() * ".gsd"
        try
            open(GSDFile, path, "w"; schema="custom") do f
                write_chunk(f, "data", UInt32(42))
                end_frame!(f)
            end
            @test_throws InvalidGSDFile HOOMDTrajectory(path, "r")
        finally
            rm(path, force=true)
        end
    end

    @testset "Schema 2.x with double precision" begin
        mktempdir() do dir
            path = joinpath(dir, "double.gsd")
            position = rand(3, 2)
            write_double(version) = open(GSDFile, path, "w"; schema="hoomd", schema_version=version) do f
                write_chunk(f, "configuration/box", [10.1, 10.1, 10.1, 0, 0, 0])
                write_chunk(f, "particles/N", UInt32(2))
                write_chunk(f, "particles/position", position)
                write_chunk(f, "particles/mass", [2.1, 3.1])
                write_chunk(f, "constraints/N", UInt32(1))
                write_chunk(f, "constraints/value", [1.1])
                end_frame!(f)
            end

            write_double((2, 0))
            open(HOOMDTrajectory, path) do traj
                @test validate(traj[1])
                @test traj[1].configuration.box == Float32[10.1, 10.1, 10.1, 0, 0, 0]
                @test traj[1].particles.position == Float32.(position)
                @test traj[1].particles.mass == Float32[2.1, 3.1]
                @test traj[1].constraints.value == Float32[1.1]
                @test read_chunk(traj.gsd, 0, "particles/position") == position
            end

            write_double((3, 0))
            @test_throws GSDVersionError HOOMDTrajectory(path)
        end
    end

    @testset "HOOMD write round-trip" begin
        path = tempname() * ".gsd"
        try
            # Write a trajectory
            open(HOOMDTrajectory, path, "w"; schema_version=(1, 4)) do traj
                # Use a source frame from the example
                open(HOOMDTrajectory, EXAMPLE_GSD, "r") do src
                    # Write first 3 frames
                    for i in 1:3
                        append!(traj, src[i])
                    end
                end
            end

            # Read back and verify
            open(HOOMDTrajectory, path, "r") do traj
                @test length(traj) == 3
                f1 = traj[1]
                @test f1.particles.N === UInt32(116)
                @test f1.configuration.step === UInt64(0)
                @test length(f1.particles.types) == 11

                f2 = traj[2]
                @test f2.configuration.step === UInt64(100)

                f3 = traj[3]
                @test f3.configuration.step === UInt64(200)
            end
        finally
            rm(path, force=true)
        end
    end

    @testset "extend!" begin
        path = tempname() * ".gsd"
        try
            open(HOOMDTrajectory, EXAMPLE_GSD, "r") do src
                open(HOOMDTrajectory, path, "w"; schema_version=(1, 4)) do traj
                    # Use extend! to copy first 5 frames
                    frames = [src[i] for i in 1:5]
                    extend!(traj, frames)
                end
            end

            open(HOOMDTrajectory, path, "r") do traj
                @test length(traj) == 5
                @test traj[1].configuration.step === UInt64(0)
                @test traj[5].configuration.step === UInt64(400)
            end
        finally
            rm(path, force=true)
        end
    end

    # Compare every field of every section, given two frames or snapshots
    same_data(a, b) = all(f -> isequal(getfield(a, f), getfield(b, f)), fieldnames(typeof(a)))
    same_frame(a, b) = all(GSD._SECTIONS) do s
        same_data(getproperty(a, s), getproperty(b, s))
    end && a.log == b.log && a.state == b.state

    # Bead-spring chain with every per-particle field away from its default
    function chain_snapshot(N)
        snap = HOOMDSnapshot(particles=ParticleData(; N), bonds=BondData(N=N - 1))
        snap.configuration.step = 10
        snap.configuration.box = [20, 21, 22, 0.1, 0.2, 0.3]
        p = snap.particles
        p.types = ["A", "Bee"]
        p.typeid = [i % 2 for i in 1:N]
        p.position = randn(3, N)
        p.orientation = randn(4, N)
        p.velocity = randn(3, N)
        p.acceleration = randn(3, N)
        p.mass = rand(N) .+ 2
        p.charge = rand(N) .+ 2
        p.diameter = rand(N) .+ 2
        p.body = collect(1:N)
        p.moment_inertia = randn(3, N)
        p.angmom = randn(4, N)
        p.image = rand(-3:-1, 3, N)
        p.type_shapes = ["{}", "{\"type\": \"Sphere\"}"]
        snap.bonds.types = ["backbone"]
        snap.bonds.group = [(0:N-2)'; (1:N-1)']
        return snap
    end

    write_frames(path, frames; mode="w") =
        open(traj -> extend!(traj, frames), HOOMDTrajectory, path, mode)

    @testset "Snapshot round trip" begin
        mktempdir() do dir
            path = joinpath(dir, "full.gsd")
            snap = chain_snapshot(6)
            # Sections with a single item are the edge case of read_chunk
            for (section, M) in ((:angles, 3), (:dihedrals, 4), (:impropers, 4), (:pairs, 2))
                data = BondData(; N=1, M)
                data.types = [string(section)]
                data.group = reshape(0:M-1, M, 1)
                setproperty!(snap, section, data)
            end
            snap.constraints = ConstraintData(N=1)
            snap.constraints.value = [1.5]
            snap.constraints.group = [0; 2;;]
            snap.log["energy"] = 1.25
            snap.log["particles/force"] = rand(3, 6)
            snap.state["hpmc/a"] = Float32[1, 2]
            write_frames(path, [snap])

            open(HOOMDTrajectory, path) do traj
                @test length(traj) == 1
                @test same_frame(traj[1], snap)
                @test validate(traj[1])
            end

            # Readers other than this package require type names stored as UInt8
            open(GSDFile, path) do f
                for name in ("particles/types", "particles/type_shapes", "bonds/types", "pairs/types")
                    @test read_chunk(f, 0, name) isa Matrix{UInt8}
                end
            end

            # One particle, and no particles at all
            for N in (1, 0)
                snap = HOOMDSnapshot(particles=ParticleData(; N))
                write_frames(path, [snap])
                open(traj -> (@test same_frame(traj[1], snap)), HOOMDTrajectory, path)
            end
        end
    end

    @testset "Frames with one particle" begin
        mktempdir() do dir
            path = joinpath(dir, "grow.gsd")
            # One particle, then three, then one again. No field has its default value.
            snaps = map((1, 3, 1)) do n
                snap = chain_snapshot(n)
                snap.log["energy"] = 1.25
                snap.log["particles/length"] = fill(2.5f0, n)
                snap.log["particles/force"] = rand(3, n)
                return snap
            end
            write_frames(path, snaps)

            open(HOOMDTrajectory, path) do traj
                for (frame, snap) in zip(traj, snaps)
                    @test same_frame(frame, snap)
                    @test frame.log["particles/length"] isa Vector{Float32}
                    @test frame.log["energy"] === 1.25
                    @test validate(frame)
                end
                # The file layer does not know about items
                @test read_chunk(traj.gsd, 0, "log/particles/length") === 2.5f0
            end

            logs = read_log(path)
            @test logs["log/particles/length"] == [fill(2.5f0, n) for n in (1, 3, 1)]
            @test all(v -> v isa Vector{Float32}, logs["log/particles/length"])
            @test logs["log/energy"] isa Vector{Float64}
            @test keys(read_log(path; scalar_only=true)) == Set(["configuration/step", "log/energy"])

            # Copying the frames keeps the logs
            copy_path = joinpath(dir, "copy.gsd")
            open(traj -> write_frames(copy_path, traj), HOOMDTrajectory, path)
            open(traj -> (@test all(splat(same_frame), zip(traj, snaps))), HOOMDTrajectory, copy_path)
        end
    end

    @testset "Per-item logs of other sections" begin
        mktempdir() do dir
            path = joinpath(dir, "items.gsd")
            sections = (:bonds => 2, :angles => 3, :dihedrals => 4, :impropers => 4, :pairs => 2)
            snap = HOOMDSnapshot(particles=ParticleData(N=4), constraints=ConstraintData(N=1))
            snap.constraints.group = [0; 1;;]
            snap.log["constraints/a"] = [0.5]
            for (section, M) in sections
                setproperty!(snap, section, BondData(; N=1, M))
                snap.log["$section/a"] = [0.5]
            end
            snap.log["particles/total"] = 3.0  # one value for four particles
            snap.log["bondsaw/a"] = 4.0        # not a section
            write_frames(path, [snap])
            open(traj -> (@test traj[1].log == snap.log), HOOMDTrajectory, path)
        end
    end

    @testset "Per-item log inherited from frame 0" begin
        mktempdir() do dir
            path = joinpath(dir, "inherited.gsd")
            # The item count of frame 0 decides, as its value is read
            for (counts, value) in (((1, 2), [2.5]), ((2, 1), 2.5))
                first, second = (HOOMDSnapshot(particles=ParticleData(; N)) for N in counts)
                first.log["particles/a"] = value
                write_frames(path, [first, second])
                open(HOOMDTrajectory, path) do traj
                    @test traj[1].log["particles/a"] == value
                    @test traj[2].log["particles/a"] == value
                end
                @test read_log(path)["log/particles/a"] == [value, value]
            end
        end
    end

    @testset "Snapshot defaults are not stored" begin
        mktempdir() do dir
            path = joinpath(dir, "defaults.gsd")
            snap = HOOMDSnapshot(particles=ParticleData(N=3))
            write_frames(path, [snap, snap])
            open(GSDFile, path) do f
                stored(k) = filter(name -> chunk_exists(f, k, name), find_chunk_names(f))
                @test stored(0) == ["configuration/step", "configuration/dimensions",
                                    "configuration/box", "particles/N", "particles/types",
                                    "particles/typeid", "particles/position"]
                @test stored(1) == ["configuration/step"]
            end
        end
    end

    @testset "Per-frame changes" begin
        mktempdir() do dir
            path = joinpath(dir, "changes.gsd")
            N = 5
            frames = HOOMDSnapshot[]
            push_copy!(snap) = push!(frames, deepcopy(snap))

            snap = chain_snapshot(N)
            snap.angles = BondData(M=3)
            snap.angles.types = ["unused"]  # types without any angle
            push_copy!(snap)
            # What a simulation loop updates
            snap.configuration.step = 20
            snap.particles.position = randn(3, N)
            snap.particles.image = rand(1:3, 3, N)
            snap.particles.velocity = randn(3, N)
            push_copy!(snap)
            # Every field back to its default although frame 0 has other values
            snap.configuration = ConfigurationData()
            push_copy!(snap)
            snap.particles = ParticleData(; N)
            push_copy!(snap)
            # The number of particles and bonds changes
            snap.particles = chain_snapshot(N + 2).particles
            snap.bonds = chain_snapshot(N + 2).bonds
            push_copy!(snap)
            snap.particles = ParticleData(N=N + 1)
            snap.bonds.N = 1
            snap.bonds.typeid = [0]
            snap.bonds.group = [0; 1;;]
            push_copy!(snap)
            # No bonds, then no particles either
            snap.bonds = BondData()
            push_copy!(snap)
            snap.particles = ParticleData()
            push_copy!(snap)
            # A section that frame 0 does not have
            snap.particles = ParticleData(; N)
            snap.pairs = BondData(N=2)
            snap.pairs.types = ["p"]
            push_copy!(snap)
            push_copy!(frames[1])

            write_frames(path, frames)
            open(HOOMDTrajectory, path) do traj
                @test length(traj) == length(frames)
                for (k, expected) in enumerate(frames)
                    @test same_frame(traj[k], expected)
                    @test validate(traj[k])
                end

                f = traj.gsd
                @test chunk_exists(f, 1, "particles/image")
                @test !chunk_exists(f, 1, "bonds/group")
                @test !chunk_exists(f, 1, "particles/typeid")
                # Back to the state of frame 0: nothing but the step is stored
                last = length(frames) - 1
                @test filter(name -> chunk_exists(f, last, name), find_chunk_names(f)) ==
                      ["configuration/step"]
            end

            # Copying a trajectory frame by frame keeps per-frame data as well
            copied = joinpath(dir, "copy.gsd")
            open(src -> write_frames(copied, src), HOOMDTrajectory, path)
            open(HOOMDTrajectory, copied) do traj
                @test all(same_frame(traj[k], frames[k]) for k in eachindex(frames))
            end

            # Continue an existing file, in both writable modes
            for mode in ("a", "r+")
                write_frames(path, frames[1:2])
                write_frames(path, frames[3:end]; mode)
                open(HOOMDTrajectory, path) do traj
                    @test length(traj) == length(frames)
                    @test all(same_frame(traj[k], frames[k]) for k in eachindex(frames))
                end
            end

            # Chunks added to a frame through the file layer, with frame 0 still buffered
            for n in (1, 3)
                open(HOOMDTrajectory, path, "w") do traj
                    f = traj.gsd
                    write_chunk(f, "configuration/step", UInt64(0))
                    write_chunk(f, "particles/N", UInt32(2))
                    write_chunk(f, "particles/position", zeros(Float32, 3, 2))
                    end_frame!(f)
                    foreach(i -> write_chunk(f, "log/e$i", Float64(i)), 1:n)
                    snap = HOOMDSnapshot(particles=ParticleData(N=2))
                    snap.configuration.step = 7
                    snap.particles.position = fill(8, 3, 2)
                    append!(traj, snap)
                end
                open(HOOMDTrajectory, path) do traj
                    @test length(traj) == 2
                    @test traj[2].configuration.step == 7
                    @test traj[2].particles.position == fill(8, 3, 2)
                    @test traj[2].log == Dict("e$i" => i for i in 1:n)
                end
            end

            # truncate! followed by a new frame 0 through the file layer
            open(HOOMDTrajectory, path, "w") do traj
                snap = HOOMDSnapshot(particles=ParticleData(N=2))
                snap.particles.position = fill(8, 3, 2)
                append!(traj, snap)
                append!(traj, snap)
                truncate!(traj.gsd)
                write_chunk(traj.gsd, "particles/N", UInt32(2))
                write_chunk(traj.gsd, "particles/position", zeros(Float32, 3, 2))
                end_frame!(traj.gsd)
                append!(traj, snap)
            end
            open(HOOMDTrajectory, path) do traj
                @test length(traj) == 2
                @test traj[2].particles.position == fill(8, 3, 2)
            end

            # Frame 0 written through the file layer and still buffered
            open(HOOMDTrajectory, path, "w") do traj
                write_chunk(traj.gsd, "particles/N", UInt32(1))
                write_chunk(traj.gsd, "particles/charge", Float32[3])
                end_frame!(traj.gsd)
                append!(traj, HOOMDSnapshot(particles=ParticleData(N=1)))
            end
            open(HOOMDTrajectory, path) do traj
                @test traj[1].particles.charge == [3]
                @test traj[2].particles.charge == [0]
            end
        end
    end

    @testset "Snapshot validation" begin
        mktempdir() do dir
            path = joinpath(dir, "invalid.gsd")
            invalid(change!) = (snap = chain_snapshot(4); change!(snap); snap)
            open(HOOMDTrajectory, path, "w") do traj
                for snap in (
                    invalid(s -> s.particles.position = zeros(4, 3)),       # N×3
                    invalid(s -> s.particles.image = zeros(3, 5)),
                    invalid(s -> s.particles.typeid = [1, 2, 1, 2]),        # 1-based
                    invalid(s -> s.bonds.group = [1 2 3; 2 3 4]),           # 1-based
                    invalid(s -> s.bonds.typeid = [0]),
                    invalid(s -> s.angles = BondData(N=1, M=2)),
                    invalid(s -> s.constraints.value = [1]),
                    invalid(s -> s.configuration.box = [1, 1, 1]),
                    invalid(s -> s.log["flag"] = true),
                    invalid(s -> s.state["name"] = "a"),
                    invalid(s -> s.log["tensor"] = zeros(2, 2, 2)),
                )
                    @test_throws ErrorException append!(traj, snap)
                end
                @test isempty(find_chunk_names(traj.gsd))  # nothing was written so far
                @test append!(traj, chain_snapshot(4)) === traj
                @test length(traj) == 1
            end
            open(HOOMDTrajectory, path) do traj
                @test_throws ArgumentError append!(traj, chain_snapshot(4))
            end
        end
    end

    @testset "Files with omitted defaults" begin
        # gsd-python leaves out default values and stores type names as Int8
        mktempdir() do dir
            path = joinpath(dir, "sparse.gsd")
            open(HOOMDTrajectory, path, "w") do traj
                f = traj.gsd
                write_chunk(f, "particles/N", UInt32(2))
                write_chunk(f, "particles/types",
                            reinterpret(Int8, GSD._encode_type_names(["A", "Bee"])))
                write_chunk(f, "particles/mass", Float32[2, 3])
                write_chunk(f, "bonds/N", UInt32(1))
                write_chunk(f, "bonds/group", UInt32[0; 1;;])
                write_chunk(f, "constraints/N", UInt32(1))
                write_chunk(f, "constraints/value", Float32[1.5])
                end_frame!(f)
                write_chunk(f, "particles/N", UInt32(1))
                write_chunk(f, "particles/charge", Float32[4])
                write_chunk(f, "bonds/N", UInt32(0))
                end_frame!(f)
            end

            open(HOOMDTrajectory, path) do traj
                @test traj[1].particles.types == ["A", "Bee"]
                @test traj[1].bonds.typeid == [0]
                @test traj[1].constraints.value == [1.5]
                # Frame 0 has another particle count: its arrays are not inherited
                p = traj[2].particles
                @test p.types == ["A", "Bee"]
                @test p.mass == [1]
                @test p.charge == [4]
                @test size(traj[2].bonds.group) == (2, 0)
            end
        end
    end
end
