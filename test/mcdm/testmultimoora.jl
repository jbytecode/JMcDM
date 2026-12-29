@testset "MULTIMOORA" begin
    # Renewable energy example of https://doi.org/10.3390/su10124481
    # The cost criteria are inferred from the printed scores
    decmat = [
        3 3 3 3 3 2 3 1 4 3 3
        2 2 3 3 4 2 4 1 2 2 3
        3 2 3 3 3 3 3 1 2 2 3
        3 3 2 3 3 3 3 2 2 3 2
        4 4 4 4 4 3 2 2 3 4 1
        3 3 3 2 3 3 3 2 3 2 2
    ]
    w = [0.240, 0.166, 0.107, 0.034, 0.066, 0.023, 0.049, 0.028, 0.095, 0.057, 0.137]
    fns = [j in (1, 2, 6, 8, 10) ? minimum : maximum for j = 1:11]

    result = multimoora(decmat, w, fns)
    @test result isa MULTIMOORAResult
    # The second ratio score is printed as 0.69 in the paper
    @test all(
        isapprox.(
            result.ratioScores,
            [0.019, 0.069, 0.019, -0.056, -0.094, -0.024],
            atol = 1e-3,
        ),
    )
    @test all(
        isapprox.(
            result.referenceScores,
            [0.032, 0.028, 0.032, 0.032, 0.064, 0.032],
            atol = 1e-3,
        ),
    )
    @test all(
        isapprox.(
            result.multiplicativeScores,
            [1.093, 1.277, 1.110, 0.901, 0.810, 0.987],
            atol = 1e-3,
        ),
    )
    # Equal reference scores share the same rank
    @test result.ranks[:, 2] == [2, 1, 2, 2, 6, 2]
    @test result.ranking == [3, 1, 2, 5, 6, 4]
    @test result.bestIndex == 2

    @test multimoora(MCDMSetting(decmat, w, fns)).ranking == result.ranking
    @test mcdm(decmat, w, fns, MULTIMOORAMethod()).ranking == result.ranking

    custom = JMcDM.Normalizations.dividebycolumnmaxnormalization
    @test mcdm(decmat, w, fns, MULTIMOORAMethod(custom)).ratioScores ==
          multimoora(decmat, w, fns, normalization = custom).ratioScores

    # Identical alternatives share the same rank
    identical = multimoora([1.0 2; 1 2], [0.5, 0.5], [maximum, minimum])
    @test identical.scores == [0, 0]
    @test identical.ranking == [1, 1]
    @test identical.bestIndex == 1
end
