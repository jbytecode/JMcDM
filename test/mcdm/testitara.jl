@testset "ITARA" begin
    # Example of Ulutaş et al. (2020), https://doi.org/10.3390/math8101672
    # The printed weights differ slightly, since they are calculated using rounded values
    thresholds = [120, 100, 100, 4, 100]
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

    result = itara(decmat, fns, thresholds = thresholds)
    @test result isa ITARAResult
    @test all(isapprox.(result.w, [0.1097, 0.3393, 0.3698, 0.1063, 0.0748], atol = 1e-3))
    @test sum(result.w) ≈ 1

    @test itara(MCDMSetting(decmat, w, fns), thresholds = thresholds).w == result.w
    @test mcdm(decmat, w, fns, ITARAMethod(thresholds, 2)).w == result.w

    # All of the thresholds are zero by default
    @test itara(decmat, fns).w == itara(decmat, fns, thresholds = zeros(5)).w
    @test mcdm(decmat, w, fns, ITARAMethod()).w == itara(decmat, fns).w

    # Weights calculated by hand: the exceeding differences are 1, 2 and 1, 1 with the column sums 8 and 10
    small = [1.0 2; 3 6; 4 2]
    @test itara(small, [maximum, maximum], thresholds = [0, 1], p = 1).w ≈ [3 / 8, 3 / 10] ./ (3 / 8 + 3 / 10)

    # None of the differences exceeds the thresholds
    @test itara(decmat, fns, thresholds = fill(1e6, 5)).w == fill(0.2, 5)

    @test_throws ArgumentError itara(decmat, fns, thresholds = [1, 2])
    @test_throws ArgumentError itara(decmat, fns, thresholds = [1, 2, 3, 4, -5])

    # A constant criterion has no weight, the weights are equal if all of them are constant
    constant = [0.1 1.5 3; 0.1 2 5; 0.1 4 4; 0.1 3 7]
    @test itara(constant, fill(maximum, 3)).w[1] == 0
    @test sum(itara(constant, fill(maximum, 3)).w) ≈ 1
    @test itara(fill(0.1, 3, 3), [maximum, minimum, maximum]).w == fill(1 / 3, 3)
end
