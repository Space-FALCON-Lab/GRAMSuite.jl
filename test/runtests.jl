using Test, Libdl
import GRAMSuite

const NATIVE_LIBRARIES_BEFORE = Set(Libdl.dllist())
@testset "GRAMSuite native-free package suite" begin
@test GRAMSuite._GRAM_WRAPPER[] === nothing
include("grid_atmosphere_tests.jl")
include("grid_contract_tests.jl")
include("near_surface_atmosphere_tests.jl")
include("near_surface_winds_tests.jl")
include("terrain_geometry_tests.jl")
include("mars_wind_endpoints_tests.jl")
include("cache_regression.jl")
include("constructor_recipe_tests.jl")
include("first_use_wind_tests.jl")
include("wind_mode_tests.jl")
include("mapyear_profile_tests.jl")
@test GRAMSuite._GRAM_WRAPPER[] === nothing
# Stricter than "no libGRAM": the suite loads no shared library at all.
@test isempty(setdiff(Set(Libdl.dllist()),NATIVE_LIBRARIES_BEFORE))
end
