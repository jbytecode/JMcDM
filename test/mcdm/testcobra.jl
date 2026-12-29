@testset "COBRA tests" verbose = true begin

    #=
    Tables 5-7 of
    Krstić, Mladen, et al. "Applicability of industry 4.0 technologies in the reverse logistics:
    A circular economy approach based on comprehensive distance based ranking (COBRA) method."
    Sustainability 14.9 (2022): 5632.
    =#
    @testset "Industry 4.0 technologies example" begin
        scale = Dict(
            "N" => 1, "VL" => 2, "L" => 3, "FL" => 4, "M" => 5,
            "FH" => 6, "H" => 7, "VH" => 8, "EH" => 9,
        )
        # Rows are the criteria C1-C16, columns are the technologies T1-T10
        evaluations = [
            "H VH VL L M H FH EH FL M",
            "EH VL L H H VH H M FL VL",
            "H L VL FL VH H VH VH FH L",
            "M H FH VL M FH FH FH L M",
            "VH VL L FH VH EH FH FH FL VL",
            "H FH L FH L FL M M M EH",
            "VH L M FL H VH FH L L N",
            "H L FH FH VL VL VL FL FH VL",
            "FL FH L L M VH H EH FH L",
            "FH M M H M M H VH M FL",
            "H VH VL FL H FH EH VH H VH",
            "H VL N FL H VH VH H M L",
            "VH H FH H H VL VL H FH M",
            "FL FL VL FH FH EH FH FH M FL",
            "FH M L FH H VH H FH M FL",
            "EH M FH H VH M VH VH M L",
        ]
        decmat = reduce(hcat, [[scale[e] for e in split(row)] for row in evaluations])
        w = [0.082, 0.061, 0.123, 0.027, 0.031, 0.035, 0.041, 0.049,
             0.018, 0.035, 0.061, 0.202, 0.049, 0.035, 0.027, 0.123]
        fns = [maximum for i = 1:16]

        result = cobra(decmat, w, fns)

        # Published values are rounded to three decimals
        atol = 0.0011

        @test result isa COBRAResult
        @test isapprox(result.positiveIdealDistances,
            [0.047, 0.210, 0.254, 0.154, 0.072, 0.088, 0.068, 0.059, 0.132, 0.211], atol = atol, norm = x -> maximum(abs, x))
        @test isapprox(result.negativeIdealDistances,
            [0.236, 0.094, 0.063, 0.125, 0.223, 0.232, 0.247, 0.232, 0.143, 0.082], atol = atol, norm = x -> maximum(abs, x))
        @test isapprox(result.positiveAverageDistances,
            [0.076, 0.026, 0.015, 0.023, 0.066, 0.083, 0.087, 0.073, 0.016, 0.017], atol = atol, norm = x -> maximum(abs, x))
        @test isapprox(result.negativeAverageDistances,
            [0.005, 0.099, 0.135, 0.052, 0.018, 0.034, 0.027, 0.010, 0.030, 0.094], atol = atol, norm = x -> maximum(abs, x))
        @test isapprox(result.scores,
            [-0.065, 0.047, 0.078, 0.014, -0.050, -0.048, -0.060, -0.059, 0.001, 0.051], atol = atol, norm = x -> maximum(abs, x))
        @test invperm(result.ranking) == [1, 8, 10, 7, 4, 5, 2, 3, 6, 9]
        @test result.bestIndex == 1

        @test mcdm(decmat, w, fns, COBRAMethod()).scores == result.scores
        @test mcdm(MCDMSetting(decmat, w, fns), COBRAMethod()).scores == result.scores
        @test cobra(MCDMSetting(decmat, w, fns)).scores == result.scores
    end

    # The published example has no cost criteria
    @testset "Cost criterion" begin
        result = cobra([2 1; 1 2], [0.5, 0.5], [maximum, minimum])

        @test result.positiveIdeal == [0.5, 0.25]
        @test result.negativeIdeal == [0.25, 0.5]

        distance = sqrt(2) / 4 + 0.0625
        @test isapprox(result.scores, [-distance / 4, distance / 4])
        @test result.bestIndex == 1
    end

    @testset "Custom normalization" begin
        decmat = [1.0 5 1 3; 5 1 4 4; 4 2 4 3; 5 1 1 5; 3 2 1 2]
        w = [0.25, 0.25, 0.25, 0.25]
        fns = [maximum, maximum, minimum, minimum]
        normalization = JMcDM.Normalizations.vectornormnormalization

        result = cobra(decmat, w, fns, normalization = normalization)

        @test result.normalizedDecisionMatrix == normalization(decmat, fns)
        @test mcdm(decmat, w, fns, COBRAMethod(normalization)).scores == result.scores
    end
end
