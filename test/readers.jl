# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Documenter

@testset "Docstring doctests and reader-facing examples" begin
    Documenter.doctest(ConformalWaterWaves; manual = false)
end
