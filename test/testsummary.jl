@testset "Summary" verbose = true begin
    tol = 0.0001
    
    dmat = hcat(
        [25.0, 21, 19, 22],
        [65.0, 78, 53, 25],
        [7.0, 6, 5, 2],
        [20.0, 24, 33, 31]
    )
    
    weights = [0.25, 0.25, 0.25, 0.25]
    fns = [maximum, maximum, minimum, maximum]


    result1 =
        JMcDM.summary(dmat, weights, fns, [:topsis, :electre, :cocoso, :copras, :moora])
    result2 = JMcDM.summary(dmat, weights, fns, [:grey, :aras, :saw, :wpm, :waspas, :edas])
    result3 = JMcDM.summary(dmat, weights, fns, [:mabac, :mairca, :rov, :marcos, :vikor])

    @test result1 isa Dict
    @test result2 isa Dict
    @test result3 isa Dict

    @test result1 == Dict{Any,Any}(
        (Colon(), :electre) => [" ", " ✅ ", " ", " ✅ "],
        (Colon(), :topsis) => [" ", " ✅ ", " ", " "],
        (Colon(), :copras) => [" ", " ", " ", " ✅ "],
        (Colon(), :cocoso) => [" ", " ✅ ", " ", " "],
        (Colon(), :moora) => [" ", " ", " ✅ ", " "],
    )
    @test result2 == Dict{Any,Any}(
        (Colon(), :aras) => [" ", " ", " ", " ✅ "],
        (Colon(), :saw) => [" ", " ", " ", " ✅ "],
        (Colon(), :wpm) => [" ", " ", " ", " ✅ "],
        (Colon(), :waspas) => [" ", " ", " ", " ✅ "],
        (Colon(), :edas) => [" ", " ", " ", " ✅ "],
        (Colon(), :grey) => [" ", " ", " ", " ✅ "],
    )
    @test result3 == Dict{Any,Any}(
        (Colon(), :mairca) => [" ", " ", " ", " ✅ "],
        (Colon(), :vikor) => [" ", " ✅ ", " ", " "],
        (Colon(), :rov) => [" ", " ", " ", " ✅ "],
        (Colon(), :mabac) => [" ", " ", " ", " ✅ "],
        (Colon(), :marcos) => [" ", " ", " ", " ✅ "],
    )

    @testset "Methods implemented in 0.8.7" begin
        newmethods = [
            :wisp => wisp,
            :raps => raps,
            :mcrat => mcrat,
            :cobra => cobra,
            :rawec => rawec,
            :rams => rams,
            :ratmi => ratmi,
            :syai => syai,
            :probid => probid,
            :sprobid => sprobid,
            :wedba => wedba,
            :multimoora => multimoora,
        ]

        result = JMcDM.summary(dmat, weights, fns, first.(newmethods))

        @test length(result) == length(newmethods)
        for (name, method) in newmethods
            best = method(dmat, weights, fns).bestIndex
            @test findall(==(" ✅ "), result[(:, name)]) == [best]
        end
    end

    @testset "Methods implemented in 0.9.0" begin
        newmethods = [
            :todim => todim,
            :cradis => cradis,
            :codas => codas,
            :moosra => moosra,
            :piv => piv,
            :lmaw => lmaw,
            :ocra => ocra,
            :aroman => aroman,
            :fuca => fuca,
        ]

        result = JMcDM.summary(dmat, weights, fns, [first.(newmethods); :ram; :psi])

        @test length(result) == length(newmethods) + 2
        for (name, method) in newmethods
            best = method(dmat, weights, fns).bestIndex
            @test findall(==(" ✅ "), result[(:, name)]) == [best]
        end
        @test findall(==(" ✅ "), result[(:, :ram)]) == [argmax(ram(dmat, weights, fns).scores)]
        # PSI does not use the weights
        @test findall(==(" ✅ "), result[(:, :psi)]) == [psi(dmat, fns).bestIndex]
    end

    @testset "Every ranking method with default options is available" begin
        # These are the weighting methods and the methods with required arguments
        excluded = [
            CriticMethod, MERECMethod, LOPCOWMethod, MPSIMethod, LODECIMethod,
            ERVDMethod, PrometheeMethod, RimMethod, SpotisMethod, SMARTMethod, Electre3Method,
        ]
        # SECA is available only if JuMP and Ipopt are loaded. It finds the weights and the scores together.
        methodnames = filter(n -> endswith(string(n), "Method") && n != :SECAMethod, names(JMcDM))
        exported = map(n -> getfield(JMcDM, n), methodnames)
        types = filter(T -> T isa Type && T <: MCDMMethod && T != MCDMMethod && !(T in excluded), exported)
        available = JMcDM.summarymethods()
        @test Set(types) == Set(typeof.(values(available)))

        result = JMcDM.summary(MCDMSetting(dmat, weights, fns), collect(keys(available)))
        @test length(result) == length(available)
        @test all(x -> " ✅ " in x, values(result))
    end

    @testset "Unknown method" begin
        @test_logs (:warn,) JMcDM.summary(dmat, weights, fns, [:unknownmethod])
        result = @test_logs (:warn,) JMcDM.summary(dmat, weights, fns, [:unknownmethod, :topsis])
        @test collect(keys(result)) == [(:, :topsis)]
    end
end
