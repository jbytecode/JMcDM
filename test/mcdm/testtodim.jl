@testset "TODIM" begin
    tol = 0.0001
    decisionMat = [
        10 11 12
        7 8 9
        4 5 6
        1 2 3
    ]
    weights = fill(1 / 3, 3)
    fns = [maximum, maximum, maximum]

    result = todim(decisionMat, weights, fns)
    @test result isa TODIMResult
    @test isapprox(
        result.scores,
        [
            1.0,
            0.75,
            0.375,
            0.0,
        ],
        atol = tol,
    )

    # Including minimum function
    fns = [maximum, maximum, minimum]
    result2 = todim(decisionMat, weights, fns)
    @test result2 isa TODIMResult

    @testset "Direction of the minimized criteria" begin
        mat = [
            1.0     0.9925
            0.8696  0.8271
            0.7391  0.8684
            0.5217  0.7895
            0.6522  0.9135
            0.6087  0.8346
            0.913   0.185
        ]
        result = todim(mat, [2, 3], [maximum, minimum])
        @test result.scores ≈ [6, 18, 7, 12, 0, 7, 31] ./ 31
        @test result.bestIndex == 7

        # Lower values are better
        costs = [3.0 30.0; 1.0 10.0; 2.0 20.0]
        result = todim(costs, [0.5, 0.5], [minimum, minimum])
        @test sortperm(result.scores, rev = true) == [2, 3, 1]

        # Minimizing a criterion is the same as maximizing its negative
        @test result.scores ≈ todim(-costs, [0.5, 0.5], [maximum, maximum]).scores
    end

    @testset "Constant criteria" begin
        for direction in [maximum, minimum]
            mat = [1.0 5.0; 2.0 5.0; 3.0 5.0]
            result = todim(mat, [0.5, 0.5], [maximum, direction])
            @test result.scores ≈ todim(mat[:, 1:1], [1.0], [maximum]).scores
            @test result.bestIndex == 3
        end

        # All of the alternatives are the same
        @test todim(ones(3, 2), [0.5, 0.5], [maximum, minimum]).scores == zeros(3)
    end
end
