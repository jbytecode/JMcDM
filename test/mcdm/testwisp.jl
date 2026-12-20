@testset "WISP tests" verbose = true begin

    #=
    Table 1 and Table 2 of
    Stanujkic, Dragisa, et al. "Comparative analysis of the simple WISP and some prominent
    MCDM methods: A python approach." Axioms 10.4 (2021): 347.
    =#
    @testset "Paper example" begin
        decmat = [
            1.0 5 1 3
            5 1 4 4
            4 2 4 3
            5 1 1 5
            3 2 1 2
        ]
        w = [0.25, 0.25, 0.25, 0.25]
        fns = [maximum, maximum, minimum, minimum]

        result = wisp(decmat, w, fns)

        @test result isa WISPResult
        @test isapprox(result.scores, [0.908, 0.690, 0.735, 0.799, 1.0], atol = 0.001)
        @test result.ranking == [5, 1, 4, 3, 2]
        @test result.bestIndex == 5

        @test mcdm(decmat, w, fns, WISPMethod()).bestIndex == 5
        @test mcdm(MCDMSetting(decmat, w, fns), WISPMethod()).scores == result.scores
    end

    @testset "Flotation machine example" begin
        decmat = [
            3.0 7 4 4 6 4 6 8 5 8
            4 6 5 5 5 5 5 8 6 9
            6 4 5 6 4 5 5 9 7 9
            5 6 6 5 3 6 4 7 8 9
            2 8 3 4 6 3 6 7 7 8
        ]
        w = [0.07, 0.07, 0.07, 0.14, 0.2, 0.08, 0.12, 0.125, 0.05, 0.075]
        fns = [maximum, minimum, maximum, maximum, minimum, maximum, minimum, maximum, minimum, maximum]

        result = wisp(decmat, w, fns)

        @test isapprox(result.scores, [0.879, 0.937, 0.996, 0.997, 0.849], atol = 0.001)
        @test result.ranking == [4, 3, 2, 1, 5]
    end

    @testset "Only beneficial or only non-beneficial criteria" begin
        decmat = [1.0 2; 5 4; 3 3]
        w = [0.5, 0.5]

        rb = wisp(decmat, w, [maximum, maximum])
        rc = wisp(decmat, w, [minimum, minimum])

        @test all(isfinite, rb.scores)
        @test all(isfinite, rc.scores)
        @test rb.bestIndex == 2
        @test rc.bestIndex == 1
    end
end
