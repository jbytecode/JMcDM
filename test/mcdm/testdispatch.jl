# A ranking method defined outside of the package
struct FirstCriterionMethod <: MCDMMethod end
struct FirstCriterionResult <: MCDMResult
    scores::Vector
end
JMcDM.mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, ::FirstCriterionMethod) where {F<:Function} =
    FirstCriterionResult(df[:, 1])
JMcDM.lowerisbetter(::FirstCriterionMethod) = true

@testset "Dispatch of the ranking methods" begin
    df = [21.0 5 3 4; 14 9 8 2; 17 2 5 6; 30 4 6 1]
    w = [0.2, 0.1, 0.3, 0.4]
    fns = [maximum, minimum, maximum, maximum]

    @testset "Every method type is either a ranking or a weighting method" begin
        weighting = [CriticMethod, MERECMethod, LOPCOWMethod, MPSIMethod, LODECIMethod]
        # It finds the weights and the scores together and has its own function
        others = [:SECAMethod, :SecaMethod]

        exported = filter(n -> endswith(string(n), "Method") && !(n in others), names(JMcDM))
        types = filter(T -> T isa Type && T <: MCDMMethod && T != MCDMMethod, map(n -> getfield(JMcDM, n), exported))
        @test length(types) >= 48

        argtypes(T) = Tuple{Matrix{Float64},Vector{Float64},Vector{Function},T}
        fallback = which(mcdm, argtypes(MCDMMethod))
        for T in types
            @test (which(mcdm, argtypes(T)) == fallback) == (T in weighting)
        end
    end

    @testset "RAM, TODIM, and CRADIS" begin
        @test mcdm(df, w, fns, RAMMethod()).scores == ram(df, w, fns).scores
        @test mcdm(df, w, fns, TODIMMethod()).scores == todim(df, w, fns).scores
        @test mcdm(df, w, fns, CradisMethod()).scores == cradis(df, w, fns).scores
        @test mcdm(MCDMSetting(df, w, fns), CradisMethod()) isa CRADISResult
    end

    @testset "Ranks of the alternatives" begin
        best = [
            ArasMethod(), COBRAMethod(), FucaMethod(), GreyMethod(), MaircaMethod(), MooraMethod(),
            MooraMethod(:ratio, JMcDM.Normalizations.vectornormnormalization), OCRAMethod(), PIVMethod(),
            SpotisMethod(fill(0.0, 4), fill(40.0, 4)), TopsisMethod(), TODIMMethod(), VikorMethod(), CradisMethod(),
        ]
        for method in best
            result = mcdm(df, w, fns, method)
            @test JMcDM.alternativeranks(method, result)[result.bestIndex] == 1
        end

        @test copeland(df, w, fns, [RAMMethod()])["Ram"] == ram(df, w, fns).ranks
        @test copeland(df, w, fns, [MULTIMOORAMethod()])["Multimoora"] == multimoora(df, w, fns).ranking
        @test_throws ArgumentError copeland(df, w, fns, [ElectreMethod()])
        @test_throws ArgumentError copeland(df, w, fns, [CriticMethod()])
    end

    @testset "copeland uses the options of the methods" begin
        ranks(scores) = invperm(sortperm(scores))
        for v in [0.0, 0.5, 1.0]
            method = VikorMethod(v, VikorMethod().normalization)
            expected = ranks(vikor(df, w, fns, v = v, normalization = method.normalization).scores)
            @test copeland(df, w, fns, [method])["Vikor"] == expected
        end

        # The same method with different options
        ratio = MooraMethod(:ratio, JMcDM.Normalizations.vectornormnormalization)
        result = copeland(df, w, fns, [MooraMethod(), ratio])
        @test sort(collect(keys(result))) == ["Copeland", "Moora", "Moora2"]
        @test result["Moora"] == ranks(moora(df, w, fns).scores)
        @test result["Moora2"] == ranks(-moora(df, w, fns, method = :ratio).scores)
    end

    @testset "User defined method" begin
        @test mcdm(df, w, fns, FirstCriterionMethod()).scores == df[:, 1]
        result = copeland(df, w, fns, [FirstCriterionMethod(), TopsisMethod()])
        @test result["Firstcriterion"] == [3, 1, 2, 4]
    end
end
