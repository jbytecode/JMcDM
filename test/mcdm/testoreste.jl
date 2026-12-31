@testset "ORESTE" begin
    # Example of Adalı and Işık (2017), Ege Academic Review 17.2. The decision matrix holds the positions 
    # of the alternatives and the weights hold the order of the criteria
    decmat = [
        7.0 2 3 1 1 4 3
        1 7 5 1 3 1 5
        2 3 3 2 2 4 1
        2 4 4 1 2 3 4
        6 1 1 3 4 5 2
        4 6 2 3 2 2 2
        5 4 1 2 2 5 3
    ]
    w = [0.2, 0.25, 0.12, 0.17, 0.12, 0.06, 0.08]
    fns = fill(minimum, 7)

    result = oreste(decmat, w, fns, beta = 0.02, gamma = 2.5, cstar = 0.05)

    @test result isa ORESTEResult
    @test result.criteriaRanks == [2, 1, 4.5, 3, 4.5, 7, 6]
    @test result.alternativeRanks[:, 1] == [7, 1, 2.5, 2.5, 6, 4, 5]
    @test result.projections[1, :] == [4.5, 1.5, 4.5, 2.5, 2.75, 5.75, 5.25]
    @test result.globalRanks[1, :] == [32.5, 2.5, 32.5, 8, 11, 43.5, 39.5]
    @test result.scores == [169.5, 190.5, 147.5, 172, 197, 173.5, 175]
    @test result.ranking == [3, 1, 4, 6, 7, 2, 5]
    @test result.bestIndex == 3

    intensities = [
        0 0.236 0.094 0.122 0.221 0.190 0.134
        0.165 0 0.114 0.051 0.264 0.158 0.170
        0.168 0.260 0 0.146 0.241 0.168 0.156
        0.114 0.114 0.063 0 0.262 0.143 0.119
        0.128 0.241 0.073 0.177 0 0.075 0.068
        0.177 0.216 0.080 0.138 0.155 0 0.099
        0.116 0.223 0.063 0.109 0.143 0.094 0
    ]
    @test all(isapprox.(result.preferenceIntensities, intensities, atol = 6e-4))

    # The paper gives '<' for both of the directions between the alternatives 2 and 4. The fourth one is preferred, 
    # since its preference intensity is greater (0.114 and 0.051)
    relations = ["I><R>RR", "<I<<RRR", ">>I>>>>", "R><I>RR", "<R<<I<<", "RR<R>IR", "RR<R>RI"]
    @test String.(collect.(eachrow(result.relations))) == relations

    # The directions of the criteria and the setting object
    setting = MCDMSetting(-decmat, w, fill(maximum, 7))
    @test oreste(setting).scores == result.scores
    @test oreste(setting, R = 2).scores == oreste(decmat, w, fns, R = 2).scores

    @testset "Projections" begin
        project(R, alpha = 0.5) = oreste(decmat, w, fns, R = R, alpha = alpha).projections[1, 1]
        # The ranks of the criterion and the alternative are 2 and 7
        @test project(1) == 4.5
        @test project(-1) ≈ 2 / (1 / 2 + 1 / 7)
        @test project(2) ≈ sqrt((4 + 49) / 2)
        @test project(Inf) == 7
        @test project(-Inf) == 2
        @test project(1, 1) == 2
        @test project(1, 0) == 7
    end

    @testset "Relations" begin
        # The same alternatives are indifferent, the dominating alternative is preferred
        df = [1.0 1 1; 1 1 1; 2 2 2]
        relations = oreste(df, [0.5, 0.3, 0.2], fill(maximum, 3)).relations
        @test String.(collect.(eachrow(relations))) == ["II<", "II<", ">>I"]

        # There is no conflict with two criteria
        @test oreste([1.0 1; 2 2], [0.6, 0.4], [maximum, maximum]).relations == ['I' '<'; '>' 'I']

        # The alternatives are good for different criteria
        @test oreste([1.0 2; 2 1], [0.5, 0.5], [maximum, maximum]).relations == ['I' 'R'; 'R' 'I']
    end

    @testset "mcdm and copeland" begin
        method = ORESTEMethod(R = 2, beta = 0.02, gamma = 2.5, cstar = 0.05)
        expected = oreste(decmat, w, fns, R = 2, beta = 0.02, gamma = 2.5, cstar = 0.05)
        @test mcdm(decmat, w, fns, method).scores == expected.scores
        @test mcdm(decmat, w, fns, method).relations == expected.relations
        @test copeland(decmat, w, fns, [ORESTEMethod()])["Oreste"] == invperm(result.ranking)
    end

    @test_throws ArgumentError oreste(decmat, w, fns, R = 0)
    @test_throws ArgumentError oreste(decmat, w, fns, alpha = 1.5)
    @test_throws ArgumentError oreste(decmat, w[1:6], fns)
    @test_throws ArgumentError oreste(decmat, w, fns[1:6])
    @test_throws ArgumentError oreste(decmat, w, fill(sum, 7))
end
