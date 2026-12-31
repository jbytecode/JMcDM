@testset "CRISUS" begin
    # Example of Adalar and Işık (2025), https://doi.org/10.24818/18423264/59.2.25.13
    decmat = [
        59.34 86.04 59.04 93.71 8.79 52.62 22.53
        42.13 68.35 70.56 482.65 21.63 74.08 20.71
        85.74 89.43 42.93 172.53 16.09 53.88 25.26
        92.5 94.78 62.34 1260.45 11.88 96.99 32.07
        51.72 59.54 45.62 1553.92 18.6 94.78 25.8
        47.41 72.84 56.29 183.75 13.16 45.32 30.91
        88.25 89.76 41.6 199.59 3.71 83.36 23.89
    ]
    fns = [maximum, maximum, maximum, maximum, maximum, minimum, minimum]
    w = fill(1 / 7, 7)

    result = crisus(decmat, fns)
    @test result isa CRISUSResult
    @test all(isapprox.(result.w, [0.107, 0.0533, 0.066, 0.4719, 0.1564, 0.0936, 0.0518], atol = 1e-4))
    @test sum(result.w) ≈ 1

    @test crisus(MCDMSetting(decmat, w, fns)).w == result.w
    @test mcdm(decmat, w, fns, CRISUSMethod()).w == result.w

    # Custom normalization
    custom = JMcDM.Normalizations.dividebycolumnmaxminnormalization
    @test mcdm(decmat, w, fns, CRISUSMethod(custom)).w ==
          crisus(decmat, fns, normalization = custom).w
    @test crisus(decmat, fns, normalization = custom).w != result.w

    # A constant criterion has no weight, the weights are equal if all of them are constant
    constant = [0.1 1.5 3; 0.1 2 5; 0.1 4 4; 0.1 3 7]
    @test crisus(constant, fill(maximum, 3)).w[1] == 0
    @test sum(crisus(constant, fill(maximum, 3)).w) ≈ 1
    @test crisus(fill(0.1, 3, 3), [maximum, minimum, maximum]).w == fill(1 / 3, 3)
end
