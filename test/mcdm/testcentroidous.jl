@testset "Centroidous" begin
    # Example of Vinogradova-Zinkevič (2024), https://doi.org/10.3390/math12142269
    decmat = [
        1498.84 512 12 5000 11.59 12 200 50
        1099.0 256 12 4900 10.65 12 50 10
        698.92 128 8 4500 7.1 10 50 12
        718.84 128 8 3900 8.16 12 50 10
        529.0 256 8 5000 4.75 32 50 12
        368.92 128 8 5000 4.4 32 50 12
        158.92 64 4 5000 4.3 13 50 2
    ]
    fns = [minimum; fill(maximum, 7)]
    w = fill(1 / 8, 8)

    result = centroidous(decmat, fns)
    @test result isa CENTROIDOUSResult
    @test all(isapprox.(result.w, [0.152, 0.154, 0.181, 0.111, 0.153, 0.062, 0.109, 0.077], atol = 6e-4))
    @test sum(result.w) ≈ 1

    @test centroidous(MCDMSetting(decmat, w, fns)).w == result.w
    @test mcdm(decmat, w, fns, CENTROIDOUSMethod()).w == result.w

    # Custom normalization
    custom = JMcDM.Normalizations.dividebycolumnmaxminnormalization
    @test mcdm(decmat, w, fns, CENTROIDOUSMethod(custom)).w ==
          centroidous(decmat, fns, normalization = custom).w
    @test centroidous(decmat, fns, normalization = custom).w != result.w

    # The weights are equal if the criteria coincide with the center
    @test centroidous([1.0 2 5; 2 4 10; 4 8 20], fill(maximum, 3)).w == fill(1 / 3, 3)

    # The third criterion is the mean of the others
    @test centroidous([0.1 0.3 0.2; 0.9 0.7 0.8], fill(maximum, 3)).w == [0.0, 0.0, 1.0]
end
