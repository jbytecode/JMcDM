@testset "WINGS" begin

    @testset "Example with negative influences" begin
        # Banaś and Michnik (2019), Appendix B. The impact and receptivity are divided by the largest one in the tables
        # The influence of B on A is 7 in Figure A1, but all of the values in the tables are obtained only if it is zero
        matrix = [
            3 0 3 0 0 8
            0 4 0 0 0 -3
            0 5 5 0 0 0
            0 0 -4 7 4 6
            0 0 0 -3 2 -5
            0 0 0 0 0 0
        ]
        result = wings(matrix)
        @test result isa WINGSResult

        # Table A1
        largest = maximum(abs, [result.impact; result.receptivity])
        @test all(isapprox.(result.impact ./ largest, [1, 0.0700, 0.7185, 0.8747, -0.4498, 0], atol = 1.01e-4))
        @test all(isapprox.(result.receptivity ./ largest, [0.2065, 0.6539, 0.2767, 0.2722, 0.4242, 0.3801], atol = 1.01e-4))
        @test all(isapprox.(result.involvement ./ largest, [1.2065, 0.7239, 0.9952, 1.1469, 0.8739, 0.3801], atol = 1.01e-4))
        @test all(isapprox.(result.role ./ largest, [0.7935, -0.5839, 0.4418, 0.6026, 0.0256, -0.3801], atol = 1.01e-4))

        # Table A2
        impact = vec(sum(abs, result.totalMatrix, dims = 2))
        receptivity = vec(sum(abs, result.totalMatrix, dims = 1))
        largest = maximum([impact; receptivity])
        @test all(isapprox.(impact ./ largest, [0.6369, 0.3121, 0.4811, 1, 0.4617, 0], atol = 1.01e-4))
        @test all(isapprox.(receptivity ./ largest, [0.1315, 0.4516, 0.5839, 0.4638, 0.2702, 0.9908], atol = 1.01e-4))
    end

    @testset "Weights" begin
        matrix = [3 2 0; 0 2 1; 1 0 1]
        result = wings(matrix)
        @test isapprox(sum(result.w), 1)
        @test isapprox(result.w, result.involvement ./ sum(result.involvement))
        # The total matrix is the sum of the powers of the scaled matrix
        @test isapprox(result.scaledMatrix, matrix ./ 10)
        @test isapprox(result.totalMatrix, sum(result.scaledMatrix^k for k = 1:60))
        # The scale is not important
        @test isapprox(wings(2 .* matrix).w, result.w)
        # Independent criteria: s / (1 - s) for the scaled strengths
        @test isapprox(wings([3 0; 0 1]).w, [3, 1 / 3] ./ (3 + 1 / 3))
        @test isapprox(wings([0 1; 0 0]).w, [0.5, 0.5])
    end

    @testset "Invalid matrices" begin
        @test_throws ArgumentError wings([1 2 3; 4 5 6])
        @test_throws ArgumentError wings([0 0; 0 0])
        @test_throws ArgumentError wings([1 0; 0 0])
        @test_throws ArgumentError wings([-1 2; 3 4])
        @test_throws ArgumentError wings([1 NaN; 2 3])
    end
end


@testset "OPA" begin

    @testset "House example" begin
        # https://en.wikipedia.org/wiki/Ordinal_priority_approach
        experts = [1, 2]
        criteria = [1 2; 2 1]
        alternatives = [[1 2; 3 1; 2 3], [1 3; 2 1; 3 2]]
        result = opa(experts, criteria, alternatives)
        @test result isa OPAResult
        @test all(isapprox.(result.expertWeights, [0.666667, 0.333333], atol = 1e-6))
        @test all(isapprox.(result.w, [0.555556, 0.444444], atol = 1e-6))
        @test all(isapprox.(result.scores, [0.425926, 0.351852, 0.222222], atol = 1e-6))
        @test result.ranking == [1, 2, 3]
        @test result.bestIndex == 1
    end

    @testset "Equal ranks and gaps" begin
        # Alkaabi and Mahjoob (2023), Tables 8-12. https://hrcak.srce.hr/file/464093
        criteria = [
            3 2 1 4 11 3 3 11 2 5 2 1 2 4 7 8 6 9 6 10
            1 2 3 3 4 5 8 4 6 5 2 3 1 4 7 9 6 5 10 9
            3 2 1 4 10 3 4 11 2 7 5 3 2 8 9 12 6 10 7 13
        ]
        alternatives = [
            [2 1 2 2 2 3 1 3 2 4 2 2 4 1 2 2 2 2 4 4; 2 1 2 2 1 2 1 2 2 3 2 1 3 1 1 1 2 1 4 3; 1 2 2 2 3 1 1 1 1 1 3 3 1 2 2 4 1 3 4 2; 3 3 2 1 4 1 1 1 4 2 1 3 2 3 2 3 2 4 4 1],
            [2 1 3 2 2 3 1 3 1 1 2 1 3 1 2 2 2 2 4 4; 1 2 3 2 1 4 1 2 1 2 2 2 3 1 1 1 2 1 4 3; 3 3 3 2 3 2 1 1 2 4 3 3 2 3 2 4 1 3 4 2; 4 4 3 1 3 1 1 1 2 3 1 4 3 2 3 3 2 4 4 1],
            [3 1 3 3 2 2 1 4 3 4 2 2 3 2 2 2 3 2 4 4; 2 1 3 2 1 1 1 1 1 3 2 1 3 2 1 1 3 1 4 3; 1 2 3 4 3 4 1 2 2 1 3 3 1 1 2 4 2 3 4 2; 4 3 3 1 4 3 1 3 4 2 1 4 2 3 3 3 3 4 4 1],
        ]
        result = opa([1, 2, 3], criteria, alternatives)
        @test all(isapprox.(result.expertWeights, [0.589135, 0.262262, 0.148754], atol = 0.004))
        @test all(isapprox.(result.scores, [0.234803, 0.312379, 0.249111, 0.203858], atol = 0.001))
        @test result.ranking == [2, 3, 1, 4]

        # The weight of the 14th criterion in the paper does not agree with the ranks in its tables, the others are proportional
        w = [
            0.092762, 0.10515, 0.0666, 0.039449, 0.022768, 0.061125, 0.0478, 0.029022, 0.0685, 0.034672, 0.077974, 0.110802,
            0.08656, 0.044946, 0.021029, 0.020759, 0.021233, 0.024357, 0.006592, 0.018051,
        ]
        others = setdiff(1:20, 14)
        @test all(isapprox.(result.w[others] ./ sum(result.w[others]), w[others] ./ sum(w[others]), atol = 2e-4))
    end

    @testset "Single expert and missing ranks" begin
        criteria = [2, 1]
        alternatives = [1 2; 2 1; 3 3]
        result = opa(criteria, alternatives)
        # The sums of 1 / h are 11/6, 5/6, and 1/3
        @test isapprox(result.scores, [11 / 12 + 5 / 6, 5 / 12 + 11 / 6, 1 / 6 + 1 / 3] ./ 4.5)
        @test isapprox(result.w, [1 / 3, 2 / 3])
        @test isapprox(result.expertWeights, [1.0])

        # The skipped alternative has no weight, and the skipped criterion is not used
        skipped = opa(criteria, [1 2; 2 1; missing missing])
        @test skipped.scores[3] == 0
        @test isapprox(skipped.scores[1:2], opa(criteria, [1 2; 2 1]).scores)
        @test opa([1, missing], alternatives).w == [1, 0]
        @test isapprox(opa([1, 1], [1 2; 2 1]).scores, [0.5, 0.5])
    end

    @testset "Invalid ranks" begin
        @test_throws ArgumentError opa([1], [1 2; 2 1], [[1 2; 2 1]])
        @test_throws ArgumentError opa([1, 2], [1 2; 2 1], [[1 2; 2 1], [1 2 3; 2 1 3]])
        @test_throws ArgumentError opa([0, 1], [1 2; 2 1], [[1 2; 2 1], [1 2; 2 1]])
        @test_throws ArgumentError opa([1.5, 2], [1 2; 2 1])
        @test_throws ArgumentError opa([missing, missing], [1 2; 2 1])
    end
end
