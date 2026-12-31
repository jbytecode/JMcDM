@testset "FlowSort tests" begin

    @testset "Flows and categories" begin
        # Pelissari et al., https://arxiv.org/abs/1912.05324, Appendix A
        decmat = [8 1 16 28; 9 3 8 12]
        profiles = [10 0 20 30; 5 5 10 15; 0 10 0 0]
        w = [0.3 * 0.2, 0.3 * 0.8, 0.7 * 0.4, 0.7 * 0.6]
        fns = [maximum, minimum, maximum, maximum]
        prefs = fill(prometUShape, 4)

        result = flowsort(decmat, profiles, w, fns, prefs, zeros(4), zeros(4))

        @test result isa FlowSortResult
        @test isapprox(result.positiveFlows, [0.667, 0.433], atol = 1e-3)
        @test isapprox(result.negativeFlows, [0.333, 0.566], atol = 1e-3)
        @test isapprox(result.scores, [0.333, -0.133], atol = 1e-3)
        @test isapprox(result.profilePositiveFlows, [1 0.333 0; 1 0.566 0], atol = 1e-3)
        @test isapprox(result.profileNegativeFlows, [0 0.666 1; 0 0.433 1], atol = 1e-3)
        @test result.categories == result.positiveCategories == result.negativeCategories == [1, 2]

        setting = MCDMSetting(decmat, w, fns)
        @test flowsort(setting, profiles, prefs, zeros(4), zeros(4)).categories == [1, 2]
        @test flowsort(decmat, profiles, 10 .* w, fns, prefs, zeros(4), zeros(4)).scores ≈ result.scores
    end

    @testset "Ten cars and three categories" begin
        # Pelissari et al., https://arxiv.org/abs/1912.01049, Tables 4 and 5
        decmat = [
            16000 12.0 185 3.1
            15750 13.5 163 3.8
            15050 11.0 173 4.0
            15260 12.0 172 3.3
            16300 10.6 183 3.7
            16050 10.8 180 3.4
            17000 11.0 170 3.8
            17500 12.9 174 3.5
            17800 11.8 170 3.8
            17060 13.9 175 3.9
        ]
        profiles = [15000 10.5 190 3.0; 16000 11.5 180 3.4; 17000 12.5 170 3.8; 18000 15.0 160 4.2]
        fns = [minimum, minimum, maximum, minimum]
        prefs = fill(prometUShape, 4)

        result = flowsort(decmat, profiles, fill(0.25, 4), fns, prefs, zeros(4), zeros(4))

        # Scenario 0 in Table 10. The second and the ninth cars have the same net flow as the third profile, so they are in 
        # the third category by the assignment rule. The paper gives the second category for the ninth car.
        @test result.categories == [1, 3, 2, 2, 2, 2, 2, 3, 3, 3]
        for i in [2, 9]
            @test result.scores[i] ≈ result.profilePositiveFlows[i, 3] - result.profileNegativeFlows[i, 3]
        end
        @test result.negativeCategories == [1, 2, 2, 1, 1, 1, 2, 2, 2, 3]

        # The categories do not depend on the other alternatives
        for i in 1:10
            single = flowsort(decmat[i:i, :], profiles, fill(0.25, 4), fns, prefs, zeros(4), zeros(4))
            @test single.categories == result.categories[i:i]
        end
    end

    @testset "Central profiles" begin
        profiles = reshape([10.0, 5.0, 0.0], 3, 1)
        decmat = reshape([12.0, 9.0, 6.0, 4.0, 1.0, -3.0], 6, 1)
        categorize(mat, fn) = flowsort(mat, fn == maximum ? profiles : -profiles, [1.0], [fn],
            [prometVShape], [nothing], [20.0], profiletype = :central)

        result = categorize(decmat, maximum)
        @test result.categories == [1, 1, 2, 2, 3, 3]
        @test result.positiveCategories == result.negativeCategories == [1, 1, 2, 2, 3, 3]
        @test categorize(-decmat, minimum).categories == result.categories

        # Two central profiles
        two = flowsort(decmat, profiles[1:2, :], [1.0], [maximum], [prometVShape], [nothing], [20.0], profiletype = :central)
        @test two.categories == [1, 1, 2, 2, 2, 2]
    end

    @testset "Outside of the limiting profiles" begin
        profiles = reshape([10.0, 5.0, 0.0], 3, 1)
        decmat = reshape([12.0, -3.0], 2, 1)
        result = flowsort(decmat, profiles, [1.0], [maximum], [prometUShape], [nothing], [nothing])
        @test result.categories == result.positiveCategories == result.negativeCategories == [1, 2]
    end

    @testset "Errors" begin
        sorting(profiles; kwargs...) = flowsort([1.0 2; 3 4], profiles, [0.5, 0.5], [maximum, minimum],
            fill(prometUShape, 2), zeros(2), zeros(2); kwargs...)
        @test sorting([5.0 0; 0 5]) isa FlowSortResult
        @test_throws ArgumentError sorting([0.0 5; 5 0])
        @test_throws ArgumentError sorting([5.0 5; 0 0])
        @test_throws ArgumentError sorting([5.0 0; 5 0])
        @test_throws ArgumentError sorting([5.0 0])
        @test_throws ArgumentError sorting([5.0 0 1; 0 5 0])
        @test_throws ArgumentError sorting([5.0 0; 0 5], profiletype = :unknown)
    end
end
