"""
        mcdm(df, w, fns, method)

    Perform selected method for a given decision matrix, weight vector, and function list.

# Arguments:
 - `df::Matrix`: n × m matrix of decision matrix in type of Matrix. 
 - `weights::Array{Float64, 1}`: m-vector of weights for criteria.
 - `fs::Array{Function, 1}`: m-vector of functions that are either maximize or minimize for each single criterion.
 - `method::MCDMMethod`: Preferred MCDMMethod.
 
# Description 
The method is one of the subtypes of MCDMMethod type that rank the alternatives. The weighting methods, 
e.g. critic, merec, and lopcow, are not supported and an `ArgumentError` is thrown for them. The options of 
the method, including the normalization function, are used in the calculations. See examples.

Each ranking method defines its own method of this function next to its type. The available ones can be listed 
using `methods(mcdm)`. A new ranking method can be added by defining

```julia
JMcDM.mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::MyMethod) where {F<:Function} = 
    mymethod(df, w, fns)
```

for a type `MyMethod <: MCDMMethod`. `copeland` uses the `scores` of the result. If the lower scores are better, 
`JMcDM.lowerisbetter(::MyMethod) = true` is also required.

# Output 
- `::MCDMResult`: An object derived from subtypes of MCDMResult type.

# Examples

```julia-repl

julia> # mcdm() for Topsis:
julia> # mcdm(df, w, fns, TopsisMethod())

julia> # mcdm() for Saw:
julia> # mcdm(df, w, fns, SawMethod())

julia> # mcdm() with optional parameters:
julia> # mcdm(df, w, fns, GreyMethod(0.6, Normalizations.maxminrangenormalization))
```

"""
function mcdm(
    df::Matrix,
    w::Array{Float64,1},
    fns::Array{F,1},
    method::MCDMMethod,
) where {F<:Function}
    throw(ArgumentError("mcdm() is not defined for $(nameof(typeof(method))). It works only with the methods that rank the alternatives. The functions of the weighting methods, e.g. critic() and merec(), are called directly."))
end


"""
    mcdm(setting, method = TopsisMethod())

    Perform selected method for a given decision matrix, weight vector, and function list.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object that holds the decision matrix, weight vector, and functions.
 - `method::MCDMMethod`: Preferred MCDMMethod. The default is TopsisMethod().
 
# Description 
The method is one of the subtypes of MCDMMethod type that rank the alternatives. See examples.

# Output 
- `::MCDMResult`: An object derived from subtypes of MCDMResult type.

# Examples

```julia-repl
julia> # mcdm() for Topsis:
julia> # mcdm(setting, TopsisMethod())

julia> # mcdm() for Saw:
julia> # mcdm(setting, SawMethod())

julia> # mcdm() with optional parameters:
julia> # mcdm(setting, GreyMethod(0.6, Normalizations.maxminrangenormalization))
```

"""
function mcdm(setting::MCDMSetting, method::T1=TopsisMethod())::MCDMResult where {T1<:MCDMMethod}

    mcdm(setting.df, setting.weights, setting.fns, method)
end


"""
    lowerisbetter(method)

Return true if the alternative with the lowest score is the best one for a ranking method. The default is false.
"""
lowerisbetter(::MCDMMethod) = false


"""
    alternativeranks(method, result)

Return the ranks of the alternatives for the result of a ranking method. The rank of the best alternative is 1.
"""
function alternativeranks(method::MCDMMethod, result::MCDMResult)
    hasproperty(result, :scores) ||
        throw(ArgumentError("$(nameof(typeof(method))) does not give a single score for each alternative"))
    return sortperm(result.scores, rev = !lowerisbetter(method)) |> invperm
end
