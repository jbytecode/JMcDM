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

    @testset "PROMETHEE I" begin
        # The example of Brans et al. (1986), https://doi.org/10.1016/0377-2217(86)90044-5
        decmat = [
            80.0 90 600 54 8 5
            65 58 200 97 1 1
            83 60 400 72 4 7
            40 80 1000 75 7 10
            52 72 600 20 3 8
            94 96 700 36 5 6
        ]
        weights = fill(1 / 6, 6)
        fns = [minimum, maximum, minimum, minimum, minimum, maximum]
        gaussian(d, q, p) = d <= 0 ? 0.0 : 1 - exp(-d^2 / (2 * 5^2))
        prefs = Function[prometQuasi, prometVShape, prometLinear, prometLevel, prometUShape, gaussian]
        qs = [10, nothing, 50, 10, nothing, nothing]
        ps = [nothing, 30, 500, 60, nothing, nothing]

        # The preference degrees in Table 3 of the paper
        degrees = [
            0 0.296 0.250 0.268 0.100 0.185
            0.462 0 0.389 0.333 0.296 0.500
            0.236 0.180 0 0.333 0.056 0.429
            0.399 0.505 0.305 0 0.223 0.212
            0.444 0.515 0.487 0.380 0 0.448
            0.286 0.399 0.250 0.432 0.133 0
        ]
        @test isapprox(JMcDM.PROMETHEE.preferencedegrees(decmat, weights, fns, prefs, qs, ps), degrees, atol = 0.005)

        result = promethee(decmat, weights, fns, prefs, qs, ps)

        @test result.positiveFlows ≈ result.scores .+ result.negativeFlows
        @test isapprox(result.positiveFlows, vec(sum(degrees, dims = 2)) ./ 5, atol = 1e-3)
        @test isapprox(result.negativeFlows, vec(sum(degrees, dims = 1)) ./ 5, atol = 1e-3)
        @test result.bestIndex == 5

        # The partial ranking: 5 -> 4 -> 6 -> 1, 5 -> 3 -> 1, and 5 -> 2
        @test result.relations == [
            :I :R :N :N :N :N
            :R :I :R :R :N :R
            :P :R :I :R :N :R
            :P :R :R :I :N :P
            :P :P :P :P :I :P
            :P :R :R :N :N :I
        ]
    end

    @testset "Relations of PROMETHEE I" begin
        relations = JMcDM.PROMETHEE.partialrelations([0.5, 0.5, 0.4, 0.6, 0.1 + 0.2, 0.3], [0.2, 0.3, 0.3, 0.3, 0.5, 0.5])
        @test relations[1, :] == [:I, :P, :P, :R, :P, :P]
        @test relations[2, :] == [:N, :I, :P, :N, :P, :P]
        @test relations[5, 6] == relations[6, 5] == :I
        for i in 1:6, j in 1:6
            @test relations[j, i] == Dict(:P => :N, :N => :P, :I => :I, :R => :R)[relations[i, j]]
        end
    end

    @testset "Weights are normalized" begin
        decmat = [1.0 9 4; 2 6 5; 3 3 8]
        fns = [maximum, minimum, maximum]
        prefs = Function[prometVShape, prometVShape, prometVShape]
        ps = [2.0, 6.0, 4.0]
        expected = promethee(decmat, [0.4, 0.3, 0.3], fns, prefs, zeros(3), ps)
        result = promethee(decmat, [4.0, 3.0, 3.0], fns, prefs, zeros(3), ps)
        @test result.scores ≈ expected.scores
        @test result.weights ≈ [0.4, 0.3, 0.3]
    end
end
