@testset "D-CRITIC" begin
    # Example of Krishnan et al. (2021), https://doi.org/10.3390/sym13060973
    decmat = [
        649 4.7 326 7.1 143
        749 5.5 401 7.3 192
        740 5.7 520 7.6 171
        400 5.7 520 11.1 179
        600 5.5 538 8.9 152
    ]
    fns = [minimum, maximum, maximum, minimum, minimum]
    w = fill(1 / 5, 5)

    result = dcritic(decmat, fns)
    @test result isa DCRITICResult
    @test all(isapprox.(result.w, [0.2021, 0.1956, 0.2031, 0.1874, 0.2118], atol = 1.5e-4))
    @test sum(result.w) ≈ 1

    @test dcritic(MCDMSetting(decmat, w, fns)).w == result.w
    @test mcdm(decmat, w, fns, DCRITICMethod()).w == result.w

    # Custom normalization
    custom = JMcDM.Normalizations.dividebycolumnmaxminnormalization
    @test mcdm(decmat, w, fns, DCRITICMethod(custom)).w ==
          dcritic(decmat, fns, normalization = custom).w
    @test dcritic(decmat, fns, normalization = custom).w != result.w

    # Perfectly correlated criteria
    @test dcritic([1.0 2; 2 4; 4 8], [maximum, maximum]).w == [0.5, 0.5]

    # A constant criterion has no weight, the weights are equal if all of them are constant
    constant = [0.1 1.5 3; 0.1 2 5; 0.1 4 4; 0.1 3 7]
    @test dcritic(constant, fill(maximum, 3)).w[1] == 0
    @test sum(dcritic(constant, fill(maximum, 3)).w) ≈ 1
    @test dcritic(fill(0.1, 3, 3), [maximum, minimum, maximum]).w == fill(1 / 3, 3)
end
