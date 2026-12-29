@testset "MPSI" begin
    # Example of Gligorić et al. (2022)
    decmat = [
        500 300 1.85 70
        700 750 1.95 120
        800 200 1.75 80
        900 600 2.00 60
    ]
    fns = [minimum, maximum, maximum, minimum]

    result = mpsi(decmat, fns)
    @test result isa MPSIResult
    @test all(isapprox.(result.w, [0.1885, 0.5763, 0.0152, 0.2200], atol = 1e-4))
    @test sum(result.w) ≈ 1

    @test mpsi(MCDMSetting(decmat, [0.25, 0.25, 0.25, 0.25], fns)).w == result.w
    @test mcdm(decmat, [0.25, 0.25, 0.25, 0.25], fns, MPSIMethod()).w == result.w

    custom = JMcDM.Normalizations.maxminrangenormalization
    @test mcdm(decmat, [0.25, 0.25, 0.25, 0.25], fns, MPSIMethod(custom)).w ==
          mpsi(decmat, fns, normalization = custom).w

    # Integer decision matrix
    @test mpsi([1 2; 2 4; 4 3], [maximum, minimum]).w ==
          mpsi([1.0 2; 2 4; 4 3], [maximum, minimum]).w

    # A constant criterion has no weight, the weights are equal if all of them are constant
    @test mpsi([0.1 1; 0.1 2; 0.1 3], [maximum, maximum]).w == [0.0, 1.0]
    @test mpsi([1.0 2; 1 2], [maximum, minimum]).w == [0.5, 0.5]
end
