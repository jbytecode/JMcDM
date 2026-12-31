@testset "MAXC" begin
    # First example of Trung et al. (2026), https://doi.org/10.31181/dma412026166
    decmat = [
        0.15 600 8.47 14.5 1.98 870
        0.2 800 6.76 14.3 1.82 1290
        0.13 550 6.58 13.8 1.66 985
        0.17 695 7.45 14.89 1.9 1311
        0.16 750 6.96 13.095 2.04 1288
    ]
    fns = fill(maximum, 6)
    w = fill(1 / 6, 6)

    result = maxc(decmat, fns)
    @test result isa MAXCResult
    @test all(isapprox.(result.w, [0.2718, 0.2065, 0.1961, 0.0634, 0.0986, 0.1636], atol = 1e-4))
    @test sum(result.w) ≈ 1

    @test maxc(MCDMSetting(decmat, w, fns)).w == result.w
    @test mcdm(decmat, w, fns, MAXCMethod()).w == result.w

    # MAXC2 weights of the same example
    vectornorm = JMcDM.Normalizations.vectornormnormalization
    maxc2 = maxc(decmat, fns, normalization = vectornorm)
    @test all(isapprox.(maxc2.w, [0.2712, 0.2062, 0.1968, 0.0639, 0.0991, 0.1628], atol = 1e-4))
    @test mcdm(decmat, w, fns, MAXCMethod(vectornorm)).w == maxc2.w

    # MAXC2 can be used when the sum of a criterion is zero
    @test sum(maxc([-1.0 2; 0 3; 1 5], [maximum, maximum], normalization = vectornorm).w) ≈ 1

    # A constant criterion has no weight, the weights are equal if all of them are constant
    constant = [0.1 1.5 3; 0.1 2 5; 0.1 4 4; 0.1 3 7]
    @test maxc(constant, fill(maximum, 3)).w[1] == 0
    @test sum(maxc(constant, fill(maximum, 3)).w) ≈ 1
    @test maxc(fill(0.1, 3, 3), [maximum, minimum, maximum]).w == fill(1 / 3, 3)
end
