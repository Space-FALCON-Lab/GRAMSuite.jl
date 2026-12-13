module WindModeTests
using Test
import GRAMSuite
const G = GRAMSuite

@testset "Wind mode default is deterministic" begin
    withenv("SPACEAGORA_GRAM_WIND_MODE" => nothing) do
        @test G._gram_wind_mode() === :nominal
    end
    withenv("SPACEAGORA_GRAM_WIND_MODE" => "auto") do
        @test G._gram_wind_mode() === :nominal
    end
    withenv("SPACEAGORA_GRAM_WIND_MODE" => "mean") do
        @test G._gram_wind_mode() === :nominal
    end
    original = G._GRAM_PERTURBED_WIND_WARNING_EMITTED[]
    G._GRAM_PERTURBED_WIND_WARNING_EMITTED[] = false
    withenv("SPACEAGORA_GRAM_WIND_MODE" => "perturbed") do
        @test_logs (:warn, r"call history") @test G._gram_wind_mode() === :perturbed
    end
    G._GRAM_PERTURBED_WIND_WARNING_EMITTED[] = original
end
end
