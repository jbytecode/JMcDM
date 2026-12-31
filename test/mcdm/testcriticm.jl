@testset "CRITIC-M" begin
    # Examples of Žižović et al. (2020), https://doi.org/10.31181/dmame2003149z

    @testset "Example 1" begin
        decmat = [8 4 10 2; 7 6 4 6; 5 5 6 7; 6 6 7 8; 5 7 6 6]
        fns = fill(maximum, 4)

        result = criticm(decmat, fns)
        @test result isa CRITICMResult
        @test all(isapprox.(result.normalizedDecisionMatrix[1, :], [1, 0.571, 1, 0.25], atol = 1e-3))
        @test all(isapprox.(result.w, [0.2405, 0.2632, 0.1825, 0.3139], atol = 2e-4))
        @test sum(result.w) ≈ 1

        w = criticm(decmat, fns, correlation = false).w
        @test all(isapprox.(w, [0.2349, 0.2726, 0.1780, 0.3145], atol = 2e-4))
    end

    @testset "Example 2" begin
        decmat = [15 525 7; 30 400 5; 50 210 8; 30 350 5; 30 400 1; 20 350 3]
        fns = [maximum, minimum, maximum]

        result = criticm(decmat, fns)
        @test all(isapprox.(result.normalizedDecisionMatrix[:, 1], [0.3, 0.6, 1, 0.6, 0.6, 0.4], atol = 1e-3))
        @test all(isapprox.(result.normalizedDecisionMatrix[:, 2], [0.4, 0.638, 1, 0.733, 0.638, 0.733], atol = 1e-3))

        # The weights of the two equations are given in the reverse order in the text of the paper. 
        # The order in Table 1 is correct.
        @test all(isapprox.(result.w, [0.1937, 0.2903, 0.5160], atol = 5e-4))
        w = criticm(decmat, fns, correlation = false).w
        @test all(isapprox.(w, [0.2670, 0.3447, 0.3883], atol = 5e-4))

        setting = MCDMSetting(decmat, fill(1 / 3, 3), fns)
        @test criticm(setting).w == result.w
        @test criticm(setting, correlation = false).w == w

        # The weights do not depend on the units
        @test criticm(decmat .* [1000 10 0.1], fns).w ≈ result.w

        # Custom normalization
        custom = JMcDM.Normalizations.maxminrangenormalization
        @test criticm(setting, normalization = custom).w == criticm(decmat, fns, normalization = custom).w
        @test criticm(decmat, fns, normalization = custom).w != result.w
    end

    @testset "Negative values" begin
        @test_throws ArgumentError criticm([1.0 -2; 2 3; 4 5], [maximum, maximum])
        @test_throws ArgumentError criticm([1.0 -2; 2 -3; 4 -5], [maximum, minimum])
    end
end
