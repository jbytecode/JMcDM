@testset "PROMETHEE group" begin

    @testset "U-Shape" begin
        @test prometUShape(0.0, 1.0, 1.0) == 0.0
        @test prometUShape(1.0, 1.0, 1.0) == 1.0
        @test prometUShape(-1.0, 1.0, 1.0) == 0.0
    end

    @testset "Quasi" begin
        @test prometQuasi(0.0, 0.5, 1.0) == 0.0
        @test prometQuasi(0.6, 0.5, 1.0) == 1.0
    end

    @testset "Level" begin
        @test prometLevel(0, 0.5, 1.0) == 0.0
        @test prometLevel(0.6, 0.5, 0.9) == 0.5
        @test prometLevel(1.0, 0.5, 0.9) == 1.0
    end

    @testset "PROMETHEE" begin
        tol = 0.005
        decmat = [
            42.0 35 43 51
            89 72 92 85
            14 85 17 40
            57 60 45 80
            48 32 43 40
            71 45 60 85
            69 40 72 55
            64 35 70 60
        ]
        qs = [49, nothing, 45, 30]
        ps = [100, 98, 95, 80]
        weights = [0.25, 0.35, 0.22, 0.18]
        fns = [maximum, maximum, maximum, maximum]
        prefs = convert(
            Array{Function, 1},
            [prometLinear, prometVShape, prometLinear, prometLinear],
        )

        result = promethee(decmat, weights, fns, prefs, qs, ps)

        @test result isa PrometheeResult
        @test isapprox(
            result.scores,
            [-0.07, 0.15, 0.06, 0.05, -0.10, 0.0, -0.03, -0.06],
            atol = tol,
        )
        @test result.bestIndex == 2

        setting = MCDMSetting(decmat, weights, fns)
        result2 = promethee(setting, prefs, qs, ps)
        @test result2 isa PrometheeResult
        @test result2.scores == result.scores
        @test result2.bestIndex == result.bestIndex

        result3 = mcdm(setting, PrometheeMethod(prefs, qs, ps))
        @test result3 isa PrometheeResult
        @test result3.scores == result.scores
        @test result3.bestIndex == result.bestIndex
    end

    @testset "PROMETHEE - all criteria minimized" begin
        decmat = [
            42.0 35 43 51
            89 72 92 85
            14 85 17 40
            57 60 45 80
            48 32 43 40
            71 45 60 85
            69 40 72 55
            64 35 70 60
        ]
        qs = [49, nothing, 45, 30]
        ps = [100, 98, 95, 80]
        weights = [0.25, 0.35, 0.22, 0.18]
        fns = [minimum, minimum, minimum, minimum]
        prefs = convert(
            Array{Function, 1},
            [prometLinear, prometVShape, prometLinear, prometLinear],
        )

        result = promethee(decmat, weights, fns, prefs, qs, ps)

        @test isapprox(
            result.scores,
            [0.07, -0.15, -0.06, -0.05, 0.10, 0.0, 0.03, 0.06],
            atol = 0.005,
        )
        @test result.bestIndex == 5
    end

    @testset "PROMETHEE with U-Shape preference functions" begin
        decmat = [1.0 9 4; 2 6 5; 3 3 8]
        weights = [0.4, 0.3, 0.3]
        fns = [maximum, minimum, maximum]
        prefs = convert(Array{Function, 1}, [prometUShape, prometUShape, prometUShape])

        result = promethee(decmat, weights, fns, prefs, zeros(3), zeros(3))

        @test isapprox(result.scores, [-1.0, 0.0, 1.0], atol = 1e-10)
        @test result.bestIndex == 3
    end

    @testset "PROMETHEE - dominating alternative is the best" begin
        # Alternative 3 is better than the others in all criteria 
        decmat = [1.0 9 4; 2 6 5; 3 3 8]
        weights = [0.4, 0.3, 0.3]
        fns = [maximum, minimum, maximum]
        prefs = convert(Array{Function, 1}, [prometVShape, prometVShape, prometVShape])

        result = promethee(decmat, weights, fns, prefs, zeros(3), [2.0, 6.0, 4.0])

        @test result.bestIndex == 3
        @test result.ranking == [1, 2, 3]
        @test isapprox(result.scores, [-0.7125, -0.075, 0.7875], atol = 1e-10)
        @test isapprox(sum(result.scores), 0.0, atol = 1e-10)

        # PrometheeMethod with Float64 parameters
        method = PrometheeMethod(prefs, zeros(3), [2.0, 6.0, 4.0])
        result2 = mcdm(decmat, weights, fns, method)
        @test result2.scores == result.scores
        @test result2.bestIndex == result.bestIndex
    end
end
