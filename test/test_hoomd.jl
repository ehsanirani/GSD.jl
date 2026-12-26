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
