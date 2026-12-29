@testset "RAPS tests" verbose = true begin

    #=
    Urošević, Katarina, et al. "Novel methods in multiple criteria decision-making process
    (MCRAT and RAPS)—application in the mining industry." Mathematics 9.16 (2021): 1980.
    =#
    @testset "Blasting pattern example (Tables 9-20)" begin
        decmat = [
            0.40 0.00235 347 101.5 1500
            0.41 0.00121 348 105.0 1500
            0.29 0.00235 364 97.5 1500
            0.30 0.00121 385 100.0 1500
            0.43 0.00235 335 125.0 1600
            0.28 0.00235 365 130.0 1600
            0.45 0.00121 310 140.0 1700
            0.29 0.00235 320 135.0 1600
            0.40 0.00062 315 175.0 1700
            0.42 0.00062 325 180.0 1700
            0.28 0.00121 280 165.0 1700
            0.29 0.00121 220 170.0 1700
        ]
        w = [0.1197, 0.6482, 0.0597, 0.1627, 0.0098]
        fns = [minimum, maximum, minimum, minimum, minimum]

        result = raps(decmat, w, fns)

        # The second column of the published input data is rounded, hence the tolerance
        published = [0.9755, 0.5746, 0.9934, 0.5950, 0.9533, 0.9700,
                     0.5432, 0.9661, 0.3348, 0.3299, 0.5601, 0.5597]

        @test result isa RAPSResult
        @test all(isapprox.(result.scores, published, atol = 0.002))
        @test isapprox(result.optimalPerimeter, 1.54067, atol = 0.001)
        @test invperm(result.ranking) == [2, 7, 1, 6, 5, 3, 10, 4, 11, 12, 8, 9]
        @test result.bestIndex == 3

        @test mcdm(decmat, w, fns, RAPSMethod()).scores == result.scores
        @test mcdm(MCDMSetting(decmat, w, fns), RAPSMethod()).scores == result.scores
        @test raps(MCDMSetting(decmat, w, fns)).scores == result.scores
    end

    @testset "Custom normalization and integer input" begin
        decmat = [1 5 1 3; 5 1 4 4; 4 2 4 3; 5 1 1 5; 3 2 1 2]
        w = [0.25, 0.25, 0.25, 0.25]
        fns = [maximum, maximum, minimum, minimum]
        normalization = JMcDM.Normalizations.maxminrangenormalization

        @test raps(decmat, w, fns).scores == raps(float(decmat), w, fns).scores

        result = raps(decmat, w, fns, normalization = normalization)

        @test result.normalizedDecisionMatrix == normalization(float(decmat), fns)
        @test mcdm(decmat, w, fns, RAPSMethod(normalization)).scores == result.scores
    end

    @testset "Only beneficial or only non-beneficial criteria" begin
        decmat = [1.0 2; 5 4; 3 3]
        w = [0.5, 0.5]

        @test raps(decmat, w, [maximum, maximum]).bestIndex == 2
        @test raps(decmat, w, [minimum, minimum]).bestIndex == 1
    end
end
