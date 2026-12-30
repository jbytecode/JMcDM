"""
        summary(decisionMat, weights, fns, methods)

Apply more methods for a given decision problem. The methods accept standard number of arguments.   

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of function that are either minimize or maximize.
 - `methods::Array{Symbol, 1}`: Array of symbols. The elements can be :topsis, :electre, :cocoso, :copras, :moora, :vikor, :grey, :aras, :saw, :wpm, :waspas, :edas, :marcos, :mabac, :mairca, :rov, :wisp, :raps, :mcrat, :cobra, :rawec, :rams, :ratmi, :syai, :probid, :sprobid, :wedba, :multimoora

# Description 
    This method outputs a summarized output using more than MCDM methods in a comparable way. 

    # Output 
- `::Matrix`: A DataFrame object, methods in columns, and alternatives in rows. Green check symbol indicates the selected alternative as the best by the corresponding method.

# Examples
```julia-repl
julia> df = DataFrame(
:age        => [6.0, 4, 12],
:size       => [140.0, 90, 140],
:price      => [150000.0, 100000, 75000],
:distance   => [950.0, 1500, 550],
:population => [1500.0, 2000, 1100]);


julia> methods = [:topsis, :electre, :vikor, :moora, :cocoso, :wpm, :waspas]

julia> w  = [0.036, 0.192, 0.326, 0.326, 0.12];

julia> fns = [maximum, minimum, maximum, maximum, maximum];


julia> result = summary(Matrix(df), w, fns, methods)
3×7 DataFrame
 Row │ topsis  electre  cocoso  moora   vikor   wpm     waspas 
     │ String  String   String  String  String  String  String 
─────┼─────────────────────────────────────────────────────────
   1 │                           ✅      ✅
   2 │  ✅      ✅       ✅                      ✅      ✅
   3 │

```
"""
function summary(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1},
    methods::Array{Symbol,1},
)::Dict where {F<:Function}

    nmethods = length(methods)
    nalternatives, _ = size(decisionMat)

    resultdf = Dict()

    check = " ✅ "

    if :topsis in methods
        topresult = topsis(decisionMat, weights, fns)
        resultdf[:, :topsis] = map(x -> if topresult.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :electre in methods
        # electre best index is a tuple 
        result = electre(decisionMat, weights, fns)
        resultdf[:, :electre] = map(x -> if x in result.bestIndex
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :cocoso in methods
        result = cocoso(decisionMat, weights, fns)
        resultdf[:, :cocoso] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :copras in methods
        result = copras(decisionMat, weights, fns)
        resultdf[:, :copras] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :moora in methods
        result = moora(decisionMat, weights, fns)
        resultdf[:, :moora] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :vikor in methods
        result = vikor(decisionMat, weights, fns)
        resultdf[:, :vikor] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :grey in methods
        result = grey(decisionMat, weights, fns)
        resultdf[:, :grey] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :aras in methods
        result = aras(decisionMat, weights, fns)
        resultdf[:, :aras] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :saw in methods
        result = saw(decisionMat, weights, fns)
        resultdf[:, :saw] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :wpm in methods
        result = wpm(decisionMat, weights, fns)
        resultdf[:, :wpm] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :waspas in methods
        result = waspas(decisionMat, weights, fns)
        resultdf[:, :waspas] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :edas in methods
        result = edas(decisionMat, weights, fns)
        resultdf[:, :edas] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :marcos in methods
        result = marcos(decisionMat, weights, fns)
        resultdf[:, :marcos] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :mabac in methods
        result = mabac(decisionMat, weights, fns)
        resultdf[:, :mabac] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :mairca in methods
        result = mairca(decisionMat, weights, fns)
        resultdf[:, :mairca] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :copras in methods
        result = copras(decisionMat, weights, fns)
        resultdf[:, :copras] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    if :rov in methods
        result = rov(decisionMat, weights, fns)
        resultdf[:, :rov] = map(x -> if result.bestIndex == x
            check
        else
            " "
        end, 1:nalternatives)
    end

    othermethods = (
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
    )

    for (name, method) in othermethods
        if name in methods
            result = method(decisionMat, weights, fns)
            resultdf[:, name] =
                map(x -> result.bestIndex == x ? check : " ", 1:nalternatives)
        end
    end

    for name in methods
        haskey(resultdf, (:, name)) || @warn "summary() does not implement the method: $name"
    end

    return resultdf

end



"""
        summary(setting, methods)

Apply more methods for a given decision problem. The methods accept standard number of arguments.   

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `methods::Array{Symbol, 1}`: Array of symbols. The elements can be :topsis, :electre, :cocoso, :copras, :moora, :vikor, :grey, :aras, :saw, :wpm, :waspas, :edas, :marcos, :mabac, :mairca, :rov, :wisp, :raps, :mcrat, :cobra, :rawec, :rams, :ratmi, :syai, :probid, :sprobid, :wedba, :multimoora

# Description 
    This method outputs a summarized output using more than MCDM methods in a comparable way. 
"""
function summary(setting::MCDMSetting, methods::Array{Symbol,1})
    summary(setting.df, setting.weights, setting.fns, methods)
end
