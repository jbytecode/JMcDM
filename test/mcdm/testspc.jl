@testset "SPC" begin
    # Example of Gligorić et al. (2023), https://doi.org/10.32604/cmes.2023.025021
    decmat = [
        169601 39.13 0.325 1.198
        170241 30.72 0.292 0.418
        172156 29.39 0.381 0.820
        172859 62.78 0.169 0.928
        177388 48.16 0.267 1.262
    ]
    fns = fill(maximum, 4)
    w = fill(1 / 4, 4)

    result = spc(decmat, fns)
    @test result isa SPCResult
    @test all(isapprox.(result.w, [0.0176, 0.3464, 0.2509, 0.3851], atol = 1e-4))
    @test sum(result.w) ≈ 1

    @test spc(MCDMSetting(decmat, w, fns)).w == result.w
    @test mcdm(decmat, w, fns, SPCMethod()).w == result.w

    # The weights do not depend on the units and the directions of the criteria
    @test spc(decmat .* [1 10 100 1000], fill(minimum, 4)).w ≈ result.w

    # Custom normalization
    custom = JMcDM.Normalizations.logarithmicnormalization
    @test mcdm(decmat .+ 1, w, fns, SPCMethod(custom)).w ==
          spc(decmat .+ 1, fns, normalization = custom).w

    @test_throws ArgumentError spc([0.0 1; 2 3], [maximum, maximum])

    # A constant criterion has no weight, the weights are equal if all of them are constant
    constant = [0.1 1.5 3; 0.1 2 5; 0.1 4 4; 0.1 3 7]
    @test spc(constant, fill(maximum, 3)).w[1] == 0
    @test sum(spc(constant, fill(maximum, 3)).w) ≈ 1
    @test spc(fill(0.1, 3, 3), [maximum, minimum, maximum]).w == fill(1 / 3, 3)
end
