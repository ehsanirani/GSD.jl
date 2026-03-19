@testset "Types and Constants" begin
    @test GSD.GSD_MAGIC === 0x65DF65DF65DF65DF
    @test GSD.GSD_INITIAL_INDEX_SIZE === 128
    @test GSD.GSD_INITIAL_NAME_BUFFER_SIZE === 1024

    # Type map
    @test GSD.GSD_TYPE_MAP[0x01] === UInt8
    @test GSD.GSD_TYPE_MAP[0x09] === Float32
    @test GSD.GSD_TYPE_MAP[0x0a] === Float64
    @test GSD.GSD_TYPE_MAP[0x0b] === Int8  # CHARACTER

    # Type sizes
    @test GSD.GSD_TYPE_SIZES[0x01] === 1
    @test GSD.GSD_TYPE_SIZES[0x04] === 8
    @test GSD.GSD_TYPE_SIZES[0x0a] === 8

    # Reverse lookup
    @test gsd_type_code(UInt8) === 0x01
    @test gsd_type_code(Float64) === 0x0a
    @test gsd_type_code(Int32) === 0x07
    @test_throws ArgumentError gsd_type_code(Float16)

    # Error types
    @test InvalidGSDFile("x") isa GSDError
    @test GSDVersionError("x") isa GSDError
    @test GSDCorruptError("x") isa GSDError
    @test GSDNamelistFull("x") isa GSDError

    # IndexEntry
    e = IndexEntry(UInt64(0), UInt64(10), Int64(256), UInt32(3), UInt16(1), 0x09, 0x00)
    @test e.frame === UInt64(0)
    @test e.N === UInt64(10)
    @test e.location === Int64(256)
    @test e.M === UInt32(3)
    @test e.id === UInt16(1)
    @test e.type_id === 0x09
    @test e.flags === 0x00
end

@testset "Header" begin
    open(EXAMPLE_GSD, "r") do io
        hdr = read_header(io)
        @test hdr.magic === GSD.GSD_MAGIC
        @test hdr.gsd_version === UInt32((2 << 16) | 1)  # v2.1
        @test hdr.application == "hoomd-rs"
        @test hdr.schema == "hoomd"
        @test hdr.index_location === UInt64(219760)
        @test hdr.namelist_location === UInt64(4352)
        @test hdr.index_allocated_entries === UInt64(1024)
        @test hdr.namelist_allocated_entries === UInt64(16)
        @test hdr.schema_version === UInt32((1 << 16) | 4)  # v1.4
    end

    # Test bad magic
    @test_throws InvalidGSDFile open(joinpath(@__DIR__, "runtests.jl"), "r") do io
        read_header(io)
    end
end

@testset "Namelist" begin
    open(EXAMPLE_GSD, "r") do io
        hdr = read_header(io)
        names, name_to_id = read_namelist(io, hdr.namelist_location,
                                          hdr.namelist_allocated_entries,
                                          hdr.gsd_version)
        @test length(names) == 15
        @test "configuration/step" in names
        @test "configuration/box" in names
        @test "particles/N" in names
        @test "particles/typeid" in names
        @test "particles/types" in names
        @test "particles/diameter" in names
        @test "particles/position" in names
        @test "bonds/N" in names
        @test "bonds/group" in names
        @test "bonds/typeid" in names
        @test "bonds/types" in names
        @test "log/particles/molecule_id" in names
        @test "log/particles/bound" in names
        @test "log/particles/valency" in names
        @test "log/particles/bound_time" in names

        # Verify name_to_id mapping
        @test name_to_id["configuration/step"] === UInt16(0)
        @test name_to_id["configuration/box"] === UInt16(1)
        @test name_to_id["particles/N"] === UInt16(2)
        @test length(name_to_id) == 15
    end
end

@testset "Index" begin
    open(EXAMPLE_GSD, "r") do io
        hdr = read_header(io)
        names, name_to_id = read_namelist(io, hdr.namelist_location,
                                          hdr.namelist_allocated_entries,
                                          hdr.gsd_version)
        index = read_index(io, hdr.index_location, hdr.index_allocated_entries)

        # Frame 0 has 15 chunks, frames 1-100 have 5 chunks each
        # Total: 15 + 100*5 = 515
        @test length(index) == 515

        # Frame count
        @test count_frames(index) == 101

        # Find specific chunks
        step_id = name_to_id["configuration/step"]
        entry = find_chunk(index, UInt64(0), step_id, hdr.gsd_version)
        @test entry !== nothing
        @test entry.frame === UInt64(0)
        @test entry.id === step_id

        # Find position chunk in frame 50
        pos_id = name_to_id["particles/position"]
        entry = find_chunk(index, UInt64(50), pos_id, hdr.gsd_version)
        @test entry !== nothing
        @test entry.frame === UInt64(50)
        @test entry.N === UInt64(116)
        @test entry.M === UInt32(3)
        @test entry.type_id === GSD.gsd_type_code(Float32)

        # Non-existent chunk returns nothing
        @test find_chunk(index, UInt64(200), step_id, hdr.gsd_version) === nothing

        # Validate entries
        fsize = filesize(EXAMPLE_GSD)
        for e in index
            @test validate_entry(e, length(names), fsize)
        end
    end
end
