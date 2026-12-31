@testset "CCSD" begin
    # Example of Ulutaş et al. (2020), https://doi.org/10.3390/math8101672
    decmat = [
        660 1000 1600 18 1200
        800 1000 1600 24 900
        980 1000 2500 24 900
        920 1500 1600 24 900
        1380 1500 1500 24 1150
        1230 1000 1600 24 1150
        680 1500 1600 18 1100
        960 2000 1600 12 1150
    ]
    fns = [minimum, maximum, maximum, maximum, maximum]
    w = fill(1 / 5, 5)

    result = ccsd(decmat, fns)
    @test result isa CCSDResult
    @test all(isapprox.(result.w, [0.1833, 0.1942, 0.1707, 0.2114, 0.2404], atol = 1e-4))
    @test sum(result.w) ≈ 1

    @test ccsd(MCDMSetting(decmat, w, fns)).w == result.w
    @test mcdm(decmat, w, fns, CCSDMethod()).w == result.w

    # Custom normalization
    custom = JMcDM.Normalizations.dividebycolumnmaxminnormalization
    @test mcdm(decmat, w, fns, CCSDMethod(1e-10, 1000, custom)).w ==
          ccsd(decmat, fns, normalization = custom).w
    @test ccsd(decmat, fns, normalization = custom).w != result.w

    # The weights satisfy the equations of the method
    N = JMcDM.Normalizations.maxminrangenormalization(decmat, fns)
    U = JMcDM.Utilities
    scores = map(1:5) do j
        others = [k for k = 1:5 if k != j]
        U.std(N[:, j]) * sqrt(1 - U.cor(N[:, j], N[:, others] * result.w[others]))
    end
    @test result.w ≈ scores ./ sum(scores)

    # The weights of this example oscillate if the iterations are not averaged
    oscillating = [5 1 7 2; 6 2 5 3; 5 2 6 6; 9 1 1 1; 5 9 2 8]
    @test_logs ccsd(oscillating, fill(maximum, 4))
    @test all(isapprox.(ccsd(oscillating, fill(maximum, 4)).w, [0.2906, 0.2821, 0.2859, 0.1414], atol = 1e-4))

    # Number of iterations is not enough
    @test_logs (:warn,) ccsd(decmat, fns, maxiter = 1)

    # Perfectly correlated criteria
    @test ccsd([1.0 2; 2 4; 4 8], [maximum, maximum]).w == [0.5, 0.5]

    # A constant criterion has no weight, the weights are equal if all of them are constant
    constant = [0.1 1.5 3; 0.1 2 5; 0.1 4 4; 0.1 3 7]
    @test ccsd(constant, fill(maximum, 3)).w[1] == 0
    @test sum(ccsd(constant, fill(maximum, 3)).w) ≈ 1
    @test ccsd(fill(0.1, 3, 3), [maximum, minimum, maximum]).w == fill(1 / 3, 3)
end
