@testset "SCIV-Weight" begin
    # Example of Akoğul (2026), https://doi.org/10.3390/math14224281
    decmat = [
        464 73.6 7 6.4
        400 89.4 18 5.1
        213 65.1 6 6.5
        279 78.2 9 6.5
        400 55.2 13 6.0
        161 82.7 3 5.3
    ]
    fns = [minimum, maximum, minimum, maximum]
    w = fill(1 / 4, 4)

    result = sciv(decmat, fns)
    @test result isa SCIVResult
    @test all(isapprox.(result.w, [0.0505, 0.224, 0.473, 0.2525], atol = 1.5e-4))
    @test sum(result.w) ≈ 1

    @test sciv(MCDMSetting(decmat, w, fns)).w == result.w
    @test mcdm(decmat, w, fns, SCIVMethod()).w == result.w

    # Custom normalization
    custom = JMcDM.Normalizations.dividebycolumnmaxminnormalization
    @test mcdm(decmat, w, fns, SCIVMethod(custom)).w == sciv(decmat, fns, normalization = custom).w

    # Tied values have the mean of their ranks
    @test JMcDM.SCIV.midranks([0.1 + 0.2, 0.3, 0.1, 0.5]) == [2.5, 2.5, 1.0, 4.0]

    @test_throws ArgumentError sciv([1.0 2; 2 4; 4 3], [maximum, maximum])
    @test_throws ArgumentError sciv([1.0 2 3; 2 4 1], fill(maximum, 3))

    # A constant criterion has no weight, the weights are equal if all of them are constant
    constant = [0.1 1.5 3; 0.1 2 5; 0.1 4 4; 0.1 3 7]
    @test sciv(constant, fill(maximum, 3)).w[1] == 0
    @test sum(sciv(constant, fill(maximum, 3)).w) ≈ 1
    @test sciv(fill(0.1, 3, 3), [maximum, minimum, maximum]).w == fill(1 / 3, 3)
end
