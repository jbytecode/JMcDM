@testset "MACBETH tests" begin

    # Karande and Chakraborty (2014), Example 1. The last criterion is qualitative and its levels from none to 
    # excellent have equal differences, so they are 0, 1, ..., 6.
    decmat = [102 3000 200 94 1; 84 1800 140 82 4; 123 2200 230 56 3; 224 2500 180 98 2]

    w = [0.1159, 0.2065, 0.2429, 0.3395, 0.0952]

    fns = [minimum, maximum, maximum, maximum, maximum]

    # The best values, and the values 10% worse than the worst ones
    good = [84, 3000, 230, 98, 6]

    neutral = [224 * 1.1, 1800 * 0.9, 140 * 0.9, 56 * 0.9, 0]

    @testset "Paper example" begin
        result = macbeth(decmat, w, fns, good = good, neutral = neutral)

        @test result isa MACBETHResult
        @test result.ranking == [1, 4, 3, 2]
        @test result.bestIndex == 1
        @test isapprox(result.scaledDecisionMatrix[:, 5], [16.67, 66.67, 50, 33.33], atol = 0.01)
        @test result.scaledDecisionMatrix[2, 1] ≈ 100
        @test result.scaledDecisionMatrix[1, 2] ≈ 100
    end

    @testset "Sensitivity analysis of the paper" begin
        # The best alternative changes at the given weight of a criterion. The thresholds in the paper are obtained 
        # if the other weights are changed proportionally, although the text says that they are changed equally.
        function best(criterion, weight)
            neww = w .* (1 - weight) / (1 - w[criterion])
            neww[criterion] = weight
            scaled = macbeth(decmat, w, fns, good = good, neutral = neutral).scaledDecisionMatrix
            return argmax(scaled * neww)
        end
        for (criterion, weight, alternative) in [(4, 0.775, 4), (3, 0.631, 3), (1, 0.786, 2), (5, 0.462, 2)]
            @test best(criterion, weight - 0.005) == 1
            @test best(criterion, weight + 0.005) == alternative
        end
    end

    @testset "Default reference levels" begin
        result = macbeth(decmat, w, fns)
        @test result.good == [84, 3000, 230, 98, 4]
        @test result.neutral == [224, 1800, 140, 56, 1]
        minmaxsaw = saw(decmat, w, fns, normalization = Normalizations.maxminrangenormalization)
        @test result.scores ≈ 100 .* minmaxsaw.scores

        # A constant criterion has no effect
        @test macbeth([1 5; 2 5; 3 5], [0.5, 0.5], [maximum, minimum]).scores == [0, 25, 50]
    end

    @testset "Values outside of the reference levels" begin
        result = macbeth([0 0; 10 10; 30 30], [0.5, 0.5], [maximum, minimum], good = [20, 10], neutral = [10, 20])
        @test result.scaledDecisionMatrix == [-100 200; 0 100; 200 -100]

        # The scores do not depend on the other alternatives if the reference levels are given
        full = macbeth(decmat, w, fns, good = good, neutral = neutral)
        reduced = macbeth(decmat[1:3, :], w, fns, good = good, neutral = neutral)
        @test reduced.scores ≈ full.scores[1:3]
    end

    @testset "Dispatch and errors" begin
        expected = macbeth(decmat, w, fns, good = good, neutral = neutral).scores
        @test mcdm(decmat, w, fns, MACBETHMethod(good = good, neutral = neutral)).scores == expected
        @test macbeth(MCDMSetting(decmat, w, fns), good = good, neutral = neutral).scores == expected
        @test mcdm(decmat, w, fns, MACBETHMethod()).scores == macbeth(decmat, w, fns).scores

        @test_throws ArgumentError macbeth(decmat, w, fns, good = neutral, neutral = good)
        @test_throws ArgumentError macbeth(decmat, w, fns, good = [1])
        @test_throws ArgumentError macbeth(decmat, w, [fns[1:4]; x -> 4.0])
    end
end
