@testset "Write" begin
    @testset "Create and write chunks" begin
        path = tempname() * ".gsd"
        try
            # Create a new file
            open(GSDFile, path, "w"; application="test", schema="test_schema",
                 schema_version=(1, 0)) do f
                @test isopen(f)
                @test schema(f) == "test_schema"
                @test application(f) == "test"
                @test schema_version(f) == (1, 0)
                @test gsd_version(f) == (2, 1)
                @test nframes(f) == 0

                # Write scalar
                write_chunk(f, "step", UInt64(0))
                # Write vector
                write_chunk(f, "position", Float32[1.0, 2.0, 3.0])
                # Write matrix (M×N)
                write_chunk(f, "matrix", Float32[1 2 3; 4 5 6])
                # Write strings
                write_chunk(f, "types", ["A", "B", "C"])
                end_frame!(f)

                # Write second frame
                write_chunk(f, "step", UInt64(100))
                write_chunk(f, "position", Float32[4.0, 5.0, 6.0])
                end_frame!(f)
            end

            # Read back and verify
            open(GSDFile, path, "r") do f
                @test nframes(f) == 2

                # Frame 0
                @test read_chunk(f, 0, "step") === UInt64(0)
                @test read_chunk(f, 0, "position") == Float32[1.0, 2.0, 3.0]

                mat = read_chunk(f, 0, "matrix")
                @test mat isa Matrix{Float32}
                @test size(mat) == (2, 3)
                @test mat == Float32[1 2 3; 4 5 6]

                types = read_chunk(f, 0, "types")
                @test types == ["A", "B", "C"]

                # Frame 1
                @test read_chunk(f, 1, "step") === UInt64(100)
                @test read_chunk(f, 1, "position") == Float32[4.0, 5.0, 6.0]
            end
        finally
            rm(path, force=true)
        end
    end

    @testset "Exclusive create mode" begin
        path = tempname() * ".gsd"
        try
            # Create with "x" should work for new file
            f = GSDFile(path, "x"; schema="test")
            close(f)
            @test isfile(path)

            # Creating again with "x" should fail
            @test_throws ArgumentError GSDFile(path, "x"; schema="test")
        finally
            rm(path, force=true)
        end
    end

    @testset "Multiple data types" begin
        path = tempname() * ".gsd"
        try
            open(GSDFile, path, "w") do f
                write_chunk(f, "u8", UInt8(42))
                write_chunk(f, "u16", UInt16(1000))
                write_chunk(f, "u32", UInt32(100000))
                write_chunk(f, "u64", UInt64(10000000))
                write_chunk(f, "i8", Int8(-1))
                write_chunk(f, "i16", Int16(-1000))
                write_chunk(f, "i32", Int32(-100000))
                write_chunk(f, "i64", Int64(-10000000))
                write_chunk(f, "f32", Float32(3.14))
                write_chunk(f, "f64", Float64(2.718281828))
                write_chunk(f, "vec_u32", UInt32[1, 2, 3, 4, 5])
                end_frame!(f)
            end

            open(GSDFile, path, "r") do f
                @test read_chunk(f, 0, "u8") === UInt8(42)
                @test read_chunk(f, 0, "u16") === UInt16(1000)
                @test read_chunk(f, 0, "u32") === UInt32(100000)
                @test read_chunk(f, 0, "u64") === UInt64(10000000)
                @test read_chunk(f, 0, "i8") === Int8(-1)
                @test read_chunk(f, 0, "i16") === Int16(-1000)
                @test read_chunk(f, 0, "i32") === Int32(-100000)
                @test read_chunk(f, 0, "i64") === Int64(-10000000)
                @test read_chunk(f, 0, "f32") === Float32(3.14)
                @test read_chunk(f, 0, "f64") === Float64(2.718281828)
                @test read_chunk(f, 0, "vec_u32") == UInt32[1, 2, 3, 4, 5]
            end
        finally
            rm(path, force=true)
        end
    end

    @testset "Append mode" begin
        path = tempname() * ".gsd"
        try
            # Create initial file
            open(GSDFile, path, "w"; schema="test") do f
                write_chunk(f, "step", UInt64(0))
                write_chunk(f, "value", Float32[1.0, 2.0])
                end_frame!(f)
            end

            # Append to it
            open(GSDFile, path, "a") do f
                write_chunk(f, "step", UInt64(100))
                write_chunk(f, "value", Float32[3.0, 4.0])
                end_frame!(f)

                write_chunk(f, "step", UInt64(200))
                write_chunk(f, "value", Float32[5.0, 6.0])
                end_frame!(f)
            end

            # Read back
            open(GSDFile, path, "r") do f
                @test nframes(f) == 3
                @test read_chunk(f, 0, "step") === UInt64(0)
                @test read_chunk(f, 1, "step") === UInt64(100)
                @test read_chunk(f, 2, "step") === UInt64(200)
                @test read_chunk(f, 0, "value") == Float32[1.0, 2.0]
                @test read_chunk(f, 2, "value") == Float32[5.0, 6.0]
            end
        finally
            rm(path, force=true)
        end
    end

    @testset "Read-write mode" begin
        path = tempname() * ".gsd"
        try
            # Create initial file
            open(GSDFile, path, "w"; schema="test") do f
                write_chunk(f, "step", UInt64(0))
                end_frame!(f)
            end

            # Open in r+ mode: read and write
            open(GSDFile, path, "r+") do f
                @test nframes(f) == 1
                @test read_chunk(f, 0, "step") === UInt64(0)

                # Write more
                write_chunk(f, "step", UInt64(100))
                end_frame!(f)
                flush(f)

                @test nframes(f) == 2
                @test read_chunk(f, 1, "step") === UInt64(100)
            end
        finally
            rm(path, force=true)
        end
    end

    @testset "Many frames (index growth)" begin
        path = tempname() * ".gsd"
        try
            n_frames = 200  # exceeds initial 128 index entries
            open(GSDFile, path, "w"; schema="test") do f
                for i in 0:n_frames-1
                    write_chunk(f, "step", UInt64(i * 100))
                    write_chunk(f, "value", Float64(i * 1.5))
                    end_frame!(f)
                end
            end

            open(GSDFile, path, "r") do f
                @test nframes(f) == n_frames
                @test read_chunk(f, 0, "step") === UInt64(0)
                @test read_chunk(f, 99, "step") === UInt64(9900)
                @test read_chunk(f, 199, "step") === UInt64(19900)
                @test read_chunk(f, 0, "value") === Float64(0.0)
                @test read_chunk(f, 100, "value") === Float64(150.0)
            end
        finally
            rm(path, force=true)
        end
    end

    @testset "Flush within a frame" begin
        path = tempname() * ".gsd"
        try
            open(GSDFile, path, "w") do f
                foreach(name -> write_chunk(f, name, Int32(0)), ("a", "b", "c"))
                end_frame!(f)
                write_chunk(f, "c", Int32(3))
                flush(f)
                @test nframes(f) == 1  # the second frame is not complete
                write_chunk(f, "a", Int32(1))
                write_chunk(f, "b", Int32(2))
                end_frame!(f)
                # Stored although end_frame! is missing
                write_chunk(f, "b", Int32(5))
                flush(f)
                write_chunk(f, "a", Int32(4))
            end

            open(GSDFile, path, "r") do f
                @test nframes(f) == 3
                @test [read_chunk(f, 1, name) for name in ("a", "b", "c")] == [1, 2, 3]
                @test [read_chunk(f, 2, name) for name in ("a", "b")] == [4, 5]
            end
        finally
            rm(path, force=true)
        end
    end

    @testset "Non-ASCII and empty string lists" begin
        path = tempname() * ".gsd"
        try
            open(GSDFile, path, "w") do f
                write_chunk(f, "units", ["µm", "kT"])
                write_chunk(f, "none", String[])
                end_frame!(f)
            end
            open(GSDFile, path, "r") do f
                @test read_chunk(f, 0, "units") == ["µm", "kT"]
                @test read_chunk(f, 0, "none") == String[]
            end
        finally
            rm(path, force=true)
        end
    end

    @testset "Frame larger than the write buffer" begin
        path = tempname() * ".gsd"
        try
            big = rand(Float32, 3, 100_000)  # > 1 MiB per chunk
            open(GSDFile, path, "w") do f
                foreach(name -> write_chunk(f, name, Int32(0)), ("a", "b", "c"))
                end_frame!(f)
                # Not in the order of frame 0
                foreach(name -> write_chunk(f, name, big), ("c", "b", "a"))
                end_frame!(f)
            end

            open(GSDFile, path, "r") do f
                @test nframes(f) == 2
                for name in ("a", "b", "c")
                    @test chunk_exists(f, 1, name) && read_chunk(f, 1, name) == big
                end
            end
        finally
            rm(path, force=true)
        end
    end

    @testset "Truncate" begin
        path = tempname() * ".gsd"
        try
            open(GSDFile, path, "w"; application="myapp", schema="myschema",
                 schema_version=(2, 3)) do f
                write_chunk(f, "step", UInt64(0))
                end_frame!(f)
                write_chunk(f, "step", UInt64(100))
                end_frame!(f)
            end

            # Truncate
            open(GSDFile, path, "r+") do f
                @test nframes(f) == 2
                truncate!(f)
                @test nframes(f) == 0
                @test schema(f) == "myschema"
                @test application(f) == "myapp"
                @test schema_version(f) == (2, 3)

                # Can write after truncate
                write_chunk(f, "step", UInt64(999))
                end_frame!(f)
            end

            open(GSDFile, path, "r") do f
                @test nframes(f) == 1
                @test read_chunk(f, 0, "step") === UInt64(999)
            end
        finally
            rm(path, force=true)
        end
    end

    @testset "Upgrade" begin
        path = tempname() * ".gsd"
        try
            # Create a file, then upgrade
            open(GSDFile, path, "w"; schema="test") do f
                write_chunk(f, "a", UInt32(1))
                write_chunk(f, "b", UInt32(2))
                end_frame!(f)
            end

            open(GSDFile, path, "r+") do f
                upgrade!(f)
                @test gsd_version(f) == (2, 1)
            end

            # Verify still readable
            open(GSDFile, path, "r") do f
                @test nframes(f) == 1
                @test read_chunk(f, 0, "a") === UInt32(1)
                @test read_chunk(f, 0, "b") === UInt32(2)
            end
        finally
            rm(path, force=true)
        end
    end
end
