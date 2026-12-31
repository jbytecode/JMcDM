@testset "WENSLO" begin
    # Example of the financial market development, https://doi.org/10.3390/math14101677
    decmat = [
        38.0 58.5 60.75 13.75 56.5 22.5
        56.0 66.5 75.25 59.25 86.0 27.5
        28.0 53.0 45.75 16.75 68.75 21.25
        33.25 56.0 53.75 12.25 72.5 22.5
        20.0 44.25 53.25 10.0 75.5 10.0
        47.25 78.5 85.0 18.0 77.0 32.5
        23.75 50.75 59.5 58.5 78.0 10.0
        10.0 43.5 41.75 11.0 65.0 13.75
        47.0 56.25 82.5 23.25 62.75 90.0
        39.25 71.5 88.0 19.75 75.25 55.0
        12.25 56.5 34.0 26.75 69.25 17.5
        16.5 71.5 33.5 10.0 64.25 10.0
        28.5 43.5 61.25 13.25 61.0 68.75
        58.25 76.25 92.75 59.75 74.0 97.5
        61.0 70.75 85.0 34.0 70.75 25.0
        34.0 49.0 45.25 15.75 70.0 26.25
        43.0 56.0 63.25 100.0 76.5 41.25
        55.5 63.0 86.25 24.5 75.5 92.5
        31.25 60.0 75.5 14.75 73.75 26.25
        34.75 55.25 50.5 11.5 68.75 22.5
        21.75 58.25 49.75 55.75 76.0 10.0
        99.5 88.25 94.5 65.25 78.25 100.0
        48.5 59.0 75.5 18.25 81.25 40.0
        45.75 72.0 76.75 17.25 85.0 87.5
        31.75 56.0 75.5 11.75 71.75 83.75
        17.75 36.5 79.75 22.5 69.0 40.0
    ]
    fns = fill(maximum, 6)
    w = fill(1 / 6, 6)

    result = wenslo(decmat, fns)
    @test result isa WENSLOResult
    @test all(isapprox.(result.w, [0.2173, 0.0348, 0.0423, 0.4517, 0.0065, 0.2474], atol = 1e-4))
    @test sum(result.w) ≈ 1

    @test wenslo(MCDMSetting(decmat, w, fns)).w == result.w
    @test mcdm(decmat, w, fns, WENSLOMethod()).w == result.w

    # Custom normalization
    custom = JMcDM.Normalizations.dividebycolumnmaxminnormalization
    @test mcdm(decmat, w, fns, WENSLOMethod(custom)).w ==
          wenslo(decmat, fns, normalization = custom).w
    @test wenslo(decmat, fns, normalization = custom).w != result.w

    # A constant criterion has no weight, the weights are equal if all of them are constant
    constant = [0.1 1.5 3; 0.1 2 5; 0.1 4 4; 0.1 3 7]
    @test wenslo(constant, fill(maximum, 3)).w[1] == 0
    @test sum(wenslo(constant, fill(maximum, 3)).w) ≈ 1
    @test wenslo(fill(0.1, 3, 3), [maximum, minimum, maximum]).w == fill(1 / 3, 3)
end
