# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test, LinearAlgebra, Random, ConformalWaterWaves, WaveTimeSteppers
import WaterWaveBase as BaseW
using WaterWaveTestSuite

const groups = [
    "api",
    "strip_transforms",
    "flat_euler",
    "variable_bed",
    "dyachenko_faraday_ehd",
    "kinematics_probes",
    "balances_noise_restarts",
    "operators_symmetries",
    "solver_precision_arrays",
    "readers",
    "mpmath_oracle",
]

@testset "ConformalWaterWaves" begin
    selected = isempty(ARGS) ? groups : ARGS
    for group in selected
        group in groups || error("Unknown test group '$group'. Choose from: $(join(groups, ", "))")
        @testset "$group" begin
            include("$group.jl")
        end
    end
end
