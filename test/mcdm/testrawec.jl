@testset "RAWEC tests" verbose = true begin

    #=
    Tables 5-7 of
    Puška, Adis, et al. "Introducing a novel multi-criteria Ranking of Alternatives with Weights
    of Criterion (RAWEC) model." MethodsX 12 (2024): 102628.
    =#
    @testset "Distribution center example" begin
        decmat = [
            5.8 35.9 2.6 10 3.2 75 35 8 6.6 3.4
            6.6 36.0 2.6 25 3.0 70 25 5 6.4 4.2
            3.6 20.8 4.8 5 4.8 70 35 10 3.4 4.6
            5.4 37.0 4.6 6 4.0 90 35 10 3.2 4.2
            5.8 105.0 4.4 6 3.6 70 40 15 5.8 3.8
            4.6 88.0 4.2 6 3.8 70 30 15 4.4 4.6
            7.2 170.0 2.6 15 2.6 80 40 5 7.0 4.2
            7.4 21.0 1.6 120 2.4 80 20 3 7.4 4.8
            6.0 36.0 3.6 6 3.4 70 40 15 6.0 4.4
            5.0 44.0 4.6 6 4.0 70 25 11 3.4 4.2
        ]
        # Recovered from the published deviations (Table 7)
        w = [0.1121, 0.1027, 0.1121, 0.1048, 0.1106, 0.0425, 0.1026, 0.0893, 0.1102, 0.1121]
        fns = [maximum, maximum, minimum, minimum, minimum, minimum, minimum, minimum, maximum, minimum]

        result = rawec(decmat, w, fns)

        @test result isa RAWECResult
        # The recovered weights sum to 0.999. Scaling them to 1 changes the deviations but not the scores
        @test all(isapprox.(result.deviations .* sum(w),
            [0.3429, 0.3346, 0.4730, 0.4453, 0.3475, 0.3991, 0.2441, 0.2284, 0.3835, 0.4137], atol = 0.0001))
        @test all(isapprox.(result.inverseDeviations .* sum(w),
            [0.4211, 0.4467, 0.1636, 0.2616, 0.3436, 0.3092, 0.4780, 0.3786, 0.3183, 0.3004], atol = 0.0001))
        @test all(isapprox.(result.scores,
            [0.1023, 0.1435, -0.4861, -0.2599, -0.0056, -0.1269, 0.3238, 0.2474, -0.0929, -0.1587], atol = 0.0002))
        @test invperm(result.ranking) == [4, 3, 10, 9, 5, 7, 1, 2, 6, 8]
        @test result.bestIndex == 7

        @test mcdm(decmat, w, fns, RAWECMethod()).scores == result.scores
        @test mcdm(MCDMSetting(decmat, w, fns), RAWECMethod()).scores == result.scores
        @test rawec(MCDMSetting(decmat, w, fns)).scores == result.scores
    end

    @testset "Custom normalizations and integer input" begin
        decmat = [1 5 1 3; 5 1 4 4; 4 2 4 3; 5 1 1 5; 3 2 1 2]
        w = [0.25, 0.25, 0.25, 0.25]
        fns = [maximum, maximum, minimum, minimum]
        normalization = JMcDM.Normalizations.maxminrangenormalization
        inversenormalization = JMcDM.Normalizations.inversemaxminrangenormalization

        @test rawec(decmat, w, fns).scores == rawec(float.(decmat), w, fns).scores

        result = rawec(decmat, w, fns,
            normalization = normalization, inversenormalization = inversenormalization)

        @test result.normalizedDecisionMatrix == normalization(float.(decmat), fns)
        @test result.inverseNormalizedDecisionMatrix == inversenormalization(float.(decmat), fns)
        @test mcdm(decmat, w, fns, RAWECMethod(normalization, inversenormalization)).scores == result.scores
    end

    @testset "Identical alternatives" begin
        result = rawec([2 3; 2 3], [0.5, 0.5], [maximum, minimum])

        @test result.scores == [0.0, 0.0]
    end
end
