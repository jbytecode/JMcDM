"""
    summarymethods()

Return the ranking methods that can be used in `summary` with their default options. The methods with required 
arguments, e.g. `PrometheeMethod`, are not included.
"""
summarymethods()::Dict{Symbol,MCDMMethod} = Dict{Symbol,MCDMMethod}(
    :topsis => TopsisMethod(),
    :electre => ElectreMethod(),
    :electre1 => Electre1Method(),
    :electre2 => Electre2Method(),
    :cocoso => CocosoMethod(),
    :copras => CoprasMethod(),
    :moora => MooraMethod(),
    :vikor => VikorMethod(),
    :grey => GreyMethod(),
    :aras => ArasMethod(),
    :saw => SawMethod(),
    :wpm => WPMMethod(),
    :waspas => WaspasMethod(),
    :edas => EdasMethod(),
    :marcos => MarcosMethod(),
    :mabac => MabacMethod(),
    :mairca => MaircaMethod(),
    :rov => ROVMethod(),
    :wisp => WISPMethod(),
    :raps => RAPSMethod(),
    :mcrat => MCRATMethod(),
    :cobra => COBRAMethod(),
    :rawec => RAWECMethod(),
    :rams => RAMSMethod(),
    :ratmi => RATMIMethod(),
    :syai => SYAIMethod(),
    :probid => PROBIDMethod(),
    :sprobid => SPROBIDMethod(),
    :wedba => WEDBAMethod(),
    :multimoora => MULTIMOORAMethod(),
    :ram => RAMMethod(),
    :todim => TODIMMethod(),
    :cradis => CradisMethod(),
    :codas => CodasMethod(),
    :moosra => MoosraMethod(),
    :piv => PIVMethod(),
    :psi => PSIMethod(),
    :lmaw => LMAWMethod(),
    :ocra => OCRAMethod(),
    :aroman => AROMANMethod(),
    :fuca => FucaMethod(),
    :oreste => ORESTEMethod(),
    :eatwios => EATWIOSMethod(),
    :mara => MARAMethod(),
    :rafsi => RAFSIMethod(),
    :regime => REGIMEMethod(),
    :macbeth => MACBETHMethod(),
    :maut => MAUTMethod(),
)


# The best index of ELECTRE and ELECTRE I is a tuple, since they can select more than one alternative
bestalternatives(method::MCDMMethod, result::MCDMResult) =
    hasproperty(result, :bestIndex) ? result.bestIndex :
    findall(==(1), alternativeranks(method, result))


"""
        summary(decisionMat, weights, fns, methods)

Apply more methods for a given decision problem. The methods accept standard number of arguments.   

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of function that are either minimize or maximize.
 - `methods::Array{Symbol, 1}`: Array of symbols. The elements can be :topsis, :electre, :cocoso, :copras, :moora, :vikor, :grey, :aras, :saw, :wpm, :waspas, :edas, :marcos, :mabac, :mairca, :rov, :wisp, :raps, :mcrat, :cobra, :rawec, :rams, :ratmi, :syai, :probid, :sprobid, :wedba, :multimoora, :ram, :todim, :cradis, :codas, :moosra, :piv, :psi, :lmaw, :ocra, :aroman, :fuca, :oreste, :eatwios, :mara, :rafsi, :regime, :macbeth, :maut, :electre1, :electre2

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

    nalternatives = size(decisionMat, 1)
    available = summarymethods()

    resultdf = Dict()

    for name in methods
        if !haskey(available, name)
            @warn "summary() does not implement the method: $name"
            continue
        end

        method = available[name]
        best = bestalternatives(method, mcdm(decisionMat, weights, fns, method))
        resultdf[:, name] = map(x -> x in best ? " ✅ " : " ", 1:nalternatives)
    end

    return resultdf

end



"""
        summary(setting, methods)

Apply more methods for a given decision problem. The methods accept standard number of arguments.   

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `methods::Array{Symbol, 1}`: Array of symbols. The elements can be :topsis, :electre, :cocoso, :copras, :moora, :vikor, :grey, :aras, :saw, :wpm, :waspas, :edas, :marcos, :mabac, :mairca, :rov, :wisp, :raps, :mcrat, :cobra, :rawec, :rams, :ratmi, :syai, :probid, :sprobid, :wedba, :multimoora, :ram, :todim, :cradis, :codas, :moosra, :piv, :psi, :lmaw, :ocra, :aroman, :fuca, :oreste, :eatwios, :mara, :rafsi, :regime, :macbeth, :maut, :electre1, :electre2

# Description 
    This method outputs a summarized output using more than MCDM methods in a comparable way. 
"""
function summary(setting::MCDMSetting, methods::Array{Symbol,1})
    summary(setting.df, setting.weights, setting.fns, methods)
end
