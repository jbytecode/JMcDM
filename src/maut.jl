module MAUT

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Utilities

export maut, MAUTResult, MAUTMethod
export mautLinear, mautExp, mautLog, mautLn, mautQuadratic, mautStep


struct MAUTMethod <: MCDMMethod
    utilities::Union{Nothing,Vector{Function}}
end

MAUTMethod() = MAUTMethod(nothing)

struct MAUTResult <: MCDMResult
    decisionMatrix::Matrix
    weights::Array{Float64,1}
    normalizedDecisionMatrix::Matrix
    utilityMatrix::Matrix
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
    mautLinear(x)

Linear utility function for MAUT.
"""
mautLinear(x::Real) = x

"""
    mautExp(x)

Exponential utility function for MAUT, (exp(x^2) - 1) / (e - 1). The utilities of the low values are close to each other.
"""
mautExp(x::Real) = expm1(x^2) / expm1(1)

"""
    mautLog(x)

Utility function for MAUT with the logarithm to base 10, log10(9x + 1). The utilities of the high values are close to each other.
"""
mautLog(x::Real) = log10(9 * x + 1)

"""
    mautLn(x)

Utility function for MAUT with the natural logarithm, log((e - 1)x + 1).
"""
mautLn(x::Real) = log(expm1(1) * x + 1)

"""
    mautQuadratic(x)

Quadratic utility function for MAUT, (2x - 1)^2. The utilities of both the best and the worst values are 1, and the utility of the 
value in the middle is 0. It should be used only if the extreme values are preferred.
"""
mautQuadratic(x::Real) = (2 * x - 1)^2

"""
    mautStep(n)

Return the step utility function for MAUT with n steps, ceil(nx) / n.
"""
function mautStep(n::Integer)
    n > 0 || throw(ArgumentError("The number of steps must be positive"))
    # The tolerance is for the rounding errors in the normalized values
    return x -> max(ceil(n * x - 1e-10), 0) / n
end


"""
        maut(decisionMat, weights, fns; utilities)

Apply MAUT (Multi-Attribute Utility Theory) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `utilities::Array{<:Function, 1}`: Optional m-vector of the marginal utility functions. The elements can be `mautLinear`, 
   `mautExp`, `mautLog`, `mautLn`, `mautQuadratic`, `mautStep(n)`, or any function that is defined on [0, 1]. The default is 
   `mautLinear` for all of the criteria.

# Description 
The values of each criterion are normalized so that the best value is 1 and the worst value is 0, and transformed using the 
marginal utility function of the criterion. The score of an alternative is the weighted sum of its marginal utilities. The 
alternative with the highest score is the best.

If the utility functions are not given, the scores are the same as the scores of `saw` with the normalization 
`Normalizations.maxminrangenormalization`.

# Output 
- `::MAUTResult`: MAUTResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [10.0 200; 15 300; 20 400];

julia> weights = [0.6, 0.4];

julia> fns = [maximum, minimum];

julia> result = maut(decmat, weights, fns, utilities = [mautExp, mautLog]);

julia> round.(result.scores, digits = 4)
3-element Vector{Float64}:
 0.4
 0.3953
 0.6

julia> result.bestIndex
3
```

# References
Ishizaka, Alessio, and Philippe Nemery. "Multi-attribute utility theory." Multi-Criteria Decision Analysis: Methods and 
Software. Wiley (2013): 81-113. https://doi.org/10.1002/9781118644898.ch4
"""
function maut(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    utilities::Union{Nothing,Vector{<:Function}} = nothing,
)::MAUTResult where {F<:Function}

    all(f -> f == maximum || f == minimum, fns) ||
        throw(ArgumentError("The elements of fns must be either maximum or minimum"))

    data = Utilities.floatifinteger(decisionMat)

    m = size(data, 2)

    isnothing(utilities) || length(utilities) == m ||
        throw(ArgumentError("utilities must have an element for each criterion"))

    w = Utilities.unitize(weights)

    normalized = zero(data)
    for j = 1:m
        lower, upper = extrema(data[:, j])
        # A constant criterion has no effect on the ranking
        lower == upper && continue
        best, worst = fns[j] == maximum ? (upper, lower) : (lower, upper)
        normalized[:, j] = (data[:, j] .- worst) ./ (best - worst)
    end

    utilitymat = copy(normalized)
    if !isnothing(utilities)
        for j = 1:m
            utilitymat[:, j] = utilities[j].(normalized[:, j])
        end
    end

    scores = utilitymat * w

    ranking = sortperm(scores, rev = true)

    bestIndex = ranking |> first

    return MAUTResult(decisionMat, w, normalized, utilitymat, scores, ranking, bestIndex)
end


"""
        maut(setting; utilities)

Apply MAUT (Multi-Attribute Utility Theory) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `utilities::Array{<:Function, 1}`: Optional m-vector of the marginal utility functions.

# Output 
- `::MAUTResult`: MAUTResult object that holds multiple outputs including scores, ranking, and best index.
"""
function maut(setting::MCDMSetting; utilities::Union{Nothing,Vector{<:Function}} = nothing)::MAUTResult
    maut(setting.df, setting.weights, setting.fns, utilities = utilities)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::MAUTMethod) where {F<:Function} =
    maut(df, w, fns, utilities = method.utilities)

end # end of module MAUT
