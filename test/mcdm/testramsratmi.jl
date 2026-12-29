@testset "RAMS and RATMI tests" verbose = true begin

    #=
    Tables 1, 9, and 10 of
    Abdulaal, Reda M. S., and Omer A. Bafail. "Two new approaches (RAMS-RATMI) in multi-criteria
    decision-making tactics." Journal of Mathematics 2022 (2022): 6725318.
    =#
    decmat = [
        80 80 1.37 1.0
        185 222 1.66 1.5
        36 53 0.90 1.6
        110 150 1.10 2.3
        62 132 1.20 2.0
        128 143 1.43 2.8
        84 63 1.13 1.5
        180 205 1.37 2.1
        46 85 1.06 1.3
        70 96 1.29 1.8
        28 44 0.96 1.1
        52 121 1.17 1.6
        54 71 1.41 1.1
        103 78 1.62 1.6
        59 86 1.05 1.3
        110 135 1.35 1.8
    ]
    w = [0.5405, 0.1802, 0.0688, 0.2015]
    fns = [maximum, maximum, minimum, minimum]

    @testset "RAMS" begin
        result = rams(decmat, w, fns)

        @test result isa RAMSResult
        # The published weights sum to 0.991. Scaling them to 1 changes the medians but not the scores
        @test isapprox(result.optimalMedian * sum(w), 0.3041, atol = 0.0001)
        @test all(isapprox.(result.scores,
            [0.5238, 0.9644, 0.3010, 0.5904, 0.3929, 0.6584, 0.4762, 0.9235,
             0.3686, 0.4118, 0.3514, 0.3727, 0.4149, 0.5499, 0.4097, 0.5926], atol = 0.0002))
        @test invperm(result.ranking) == [7, 1, 16, 5, 12, 3, 8, 2, 14, 10, 15, 13, 9, 6, 11, 4]
        @test result.bestIndex == 2

        @test mcdm(decmat, w, fns, RAMSMethod()).scores == result.scores
        @test mcdm(MCDMSetting(decmat, w, fns), RAMSMethod()).scores == result.scores
        @test rams(MCDMSetting(decmat, w, fns)).scores == result.scores
    end

    @testset "RATMI" begin
        result = ratmi(decmat, w, fns)

        @test result isa RATMIResult
        @test all(isapprox.(result.scores,
            [0.3396, 1.0000, 0.0059, 0.4581, 0.1681, 0.5532, 0.2876, 0.9359,
             0.1066, 0.1950, 0.0380, 0.1303, 0.1691, 0.3995, 0.1755, 0.4621], atol = 0.0003))
        @test invperm(result.ranking) == [7, 1, 16, 5, 12, 3, 8, 2, 14, 9, 15, 13, 11, 6, 10, 4]
        @test result.bestIndex == 2

        @test mcdm(decmat, w, fns, RATMIMethod()).scores == result.scores
        @test mcdm(MCDMSetting(decmat, w, fns), RATMIMethod()).scores == result.scores
        @test ratmi(MCDMSetting(decmat, w, fns)).scores == result.scores
    end

    @testset "Strategy weight" begin
        rescale(x) = (x .- minimum(x)) ./ (maximum(x) - minimum(x))

        @test ratmi(decmat, w, fns, v = 1).scores == rescale(mcrat(decmat, w, fns).scores)
        @test ratmi(decmat, w, fns, v = 0).scores == rescale(rams(decmat, w, fns).scores)
        @test mcdm(decmat, w, fns, RATMIMethod(0.3)).scores == ratmi(decmat, w, fns, v = 0.3).scores
        @test_throws ErrorException ratmi(decmat, w, fns, v = 1.5)
        @test ratmi([2 3; 2 3], [0.5, 0.5], [maximum, minimum]).scores == [0.0, 0.0]
    end

    @testset "Custom normalization" begin
        normalization = JMcDM.Normalizations.vectornormnormalization
        benefit = [maximum, maximum, maximum, maximum]

        result = rams(decmat, w, benefit, normalization = normalization)

        @test result.normalizedDecisionMatrix == normalization(decmat, benefit)
        @test mcdm(decmat, w, benefit, RAMSMethod(normalization)).scores == result.scores
        @test mcdm(decmat, w, benefit, RATMIMethod(0.5, normalization)).scores ==
              ratmi(decmat, w, benefit, normalization = normalization).scores
    end
end
