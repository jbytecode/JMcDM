@testset "LOGSTA" begin
    # Examples of Stević et al. (2025), https://doi.org/10.2507/IJSIMM24-4-738
    decmat = [
        368 262 495 198 618
        988 336 780 31 860
        38 680 716 745 806
        886 137 904 501 577
        914 722 891 480 183
        797 107 335 905 240
        99 654 699 610 887
    ]
    fns = fill(maximum, 5)
    w = fill(1 / 5, 5)

    result = logsta(decmat, fns)
    @test result isa LOGSTAResult
    @test all(isapprox.(result.w, [0.3064, 0.1909, 0.0781, 0.2799, 0.1447], atol = 1e-4))
    @test sum(result.w) ≈ 1

    @test logsta(MCDMSetting(decmat, w, fns)).w == result.w

    mixed = [minimum, maximum, minimum, maximum, minimum]
    @test all(isapprox.(logsta(decmat, fill(minimum, 5)).w, [0.3078, 0.1902, 0.0775, 0.2807, 0.1439], atol = 1e-4))
    @test all(isapprox.(logsta(decmat, mixed).w, [0.0924, 0.3411, 0.0233, 0.5000, 0.0432], atol = 1e-4))

    # Second example. The printed weights have small rounding errors.
    decmat2 = [
        29 472 97 519 826 804
        490 60 819 973 84 61
        168 682 818 649 134 400
        979 43 723 801 174 527
        713 72 150 454 391 417
        501 522 660 433 832 657
    ]
    @test all(isapprox.(logsta(decmat2, fill(maximum, 6)).w, [0.2241, 0.2401, 0.1586, 0.0507, 0.1705, 0.1560], atol = 2e-4))
    @test all(isapprox.(logsta(decmat2, fill(minimum, 6)).w, [0.2251, 0.2412, 0.1581, 0.0502, 0.1699, 0.1555], atol = 2e-4))

    # The values of a criterion can be on both sides of one, since Eqs. (3) and (4) have absolute values.
    # The expected weights are calculated from the equations of the paper outside of the package.
    around = [0.5 5 2; 4 2 7; 3 4 3; 8 9 5]
    @test all(isapprox.(logsta(around, fill(maximum, 3)).w, [0.4772, 0.2635, 0.2593], atol = 1e-4))
    @test all(isapprox.(logsta(around, [minimum, maximum, minimum]).w, [0.4214, 0.4307, 0.1479], atol = 1e-4))
    @test all(isapprox.(logsta([0.5 2; 4 3], [maximum, maximum]).w, [0.9017, 0.0983], atol = 1e-4))
    @test all(>(0), JMcDM.Normalizations.logarithmicnormalization(around, fill(maximum, 3)))

    # The values are not positive
    @test_throws ArgumentError logsta([0.0 1; 2 3], [maximum, maximum])
    # The normalized value of one is zero
    @test_throws ArgumentError logsta([1.0 2; 4 3], [maximum, maximum])
    # The product of the values is one
    @test_throws ArgumentError logsta([0.5 2; 2 3], [maximum, maximum])
    @test_throws ArgumentError logsta([0.1 2; 2 3; 5 4], [maximum, maximum])
    # All of the normalized values are one
    @test_throws ArgumentError logsta([0.5 2; 2 3; 2 4], [maximum, maximum])

    # Custom normalization
    custom = JMcDM.Normalizations.dividebycolumnsumnormalization
    @test logsta(MCDMSetting(decmat, w, fns), normalization = custom).w ==
          logsta(decmat, fns, normalization = custom).w
    @test logsta(decmat, fns, normalization = custom).w != result.w

    # A constant criterion has no weight, the weights are equal if all of them are constant
    constant = [0.1 1.5 3; 0.1 2 5; 0.1 4 4; 0.1 3 7]
    @test logsta(constant, fill(maximum, 3)).w[1] == 0
    @test sum(logsta(constant, fill(maximum, 3)).w) ≈ 1
    @test logsta(fill(0.1, 3, 3), [maximum, minimum, maximum]).w == fill(1 / 3, 3)
end
