module SMART

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Utilities

export smart, smartweights, SMARTResult, SMARTMethod


struct SMARTMethod <: MCDMMethod
    lowerbounds::Vector{Float64}
    upperbounds::Vector{Float64}
end

struct SMARTResult <: MCDMResult
    decisionMatrix::Matrix
    weights::Array{Float64,1}
    grades::Matrix
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        smartweights(grades)

Return the weights of the criteria for the grades given by the decision maker in SMART.

# Arguments:
 - `grades::Vector`: m-vector of the grades of the criteria, usually between 4 and 10. The higher grades are more important.

# Description 
The weights are proportional to `sqrt(2) .^ grades`, so a criterion is twice as important as another one if its grade is 2 more.

# Examples
```julia-repl
julia> round.(smartweights([8, 7, 4, 6, 5, 9]), digits = 3)
6-element Vector{Float64}:
 0.237
 0.167
 0.059
 0.118
 0.084
 0.335
```
"""
function smartweights(grades::Vector{<:Real})::Vector{Float64}
    isempty(grades) && throw(ArgumentError("The grades are empty"))
    return Utilities.scorestoweights(sqrt(2) .^ (grades .- maximum(grades)))
end


"""
        smart(decisionMat, weights, fns, lowerbounds, upperbounds)

Apply SMART (Simple Multi-Attribute Rating Technique) for a given matrix and weights, using the geometric scale of Lootsma.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
   `smartweights` returns the weights for the grades of the criteria.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `lowerbounds::Vector`: m-vector of the lower bounds of the acceptable values of the criteria.
 - `upperbounds::Vector`: m-vector of the upper bounds of the acceptable values of the criteria.

# Description 
The target is the upper bound for the maximized and the lower bound for the minimized criteria. The grade of a value is 
10 - log2(64d), where d is the distance to the target divided by the distance between the bounds. The grade decreases by 1 if the 
distance to the target is doubled. It is 4 (poor) at the other bound, less than 4 for the values out of this bound, and 10 
(excellent) if d is not greater than 1/64. The score of an alternative is the weighted sum of its grades. The alternative with 
the highest score is the best.

The scale is designed for quantitative criteria such as price or distance. If a criterion is already measured on a qualitative 
scale with equal steps, the logarithm should not be applied to it again.

# Output 
- `::SMARTResult`: SMARTResult object that holds multiple outputs including grades, scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [20300 95.0; 25000 98.75; 40000 100.0];

julia> weights = smartweights([7, 5]);

julia> fns = [minimum, maximum];

julia> result = smart(decmat, weights, fns, [20000, 95], [40000, 100]);

julia> round.(result.grades, digits = 2)
3×2 Matrix{Float64}:
 10.0   4.0
  6.0   6.0
  4.0  10.0

julia> result.bestIndex
1
```

# References
Lootsma, Freerk A. "Context-Related Scaling of Human Judgement in the Multiplicative AHP, SMART, and ELECTRE." IIASA Working 
Paper WP-93-039 (1993). https://pure.iiasa.ac.at/id/eprint/3774/
"""
function smart(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1},
    lowerbounds::Vector{<:Real},
    upperbounds::Vector{<:Real},
)::SMARTResult where {F<:Function}

    all(f -> f == maximum || f == minimum, fns) ||
        throw(ArgumentError("The elements of fns must be either maximum or minimum"))

    n, m = size(decisionMat)

    length(lowerbounds) == length(upperbounds) == m ||
        throw(ArgumentError("The bounds must have an element for each criterion"))

    all(lowerbounds .< upperbounds) ||
        throw(ArgumentError("The lower bounds must be smaller than the upper bounds"))

    w = Utilities.unitize(weights)

    grades = zeros(Float64, n, m)
    for j = 1:m, i = 1:n
        distance = fns[j] == maximum ? upperbounds[j] - decisionMat[i, j] : decisionMat[i, j] - lowerbounds[j]
        relative = distance / (upperbounds[j] - lowerbounds[j])
        grades[i, j] = 10 - log2(max(64 * relative, 1))
    end

    scores = grades * w

    ranking = sortperm(scores, rev = true)

    bestIndex = ranking |> first

    return SMARTResult(decisionMat, w, grades, scores, ranking, bestIndex)
end


"""
        smart(setting, lowerbounds, upperbounds)

Apply SMART (Simple Multi-Attribute Rating Technique) for a given matrix and weights, using the geometric scale of Lootsma.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `lowerbounds::Vector`: m-vector of the lower bounds of the acceptable values of the criteria.
 - `upperbounds::Vector`: m-vector of the upper bounds of the acceptable values of the criteria.

# Output 
- `::SMARTResult`: SMARTResult object that holds multiple outputs including grades, scores, ranking, and best index.
"""
function smart(setting::MCDMSetting, lowerbounds::Vector{<:Real}, upperbounds::Vector{<:Real})::SMARTResult
    smart(setting.df, setting.weights, setting.fns, lowerbounds, upperbounds)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::SMARTMethod) where {F<:Function} =
    smart(df, w, fns, method.lowerbounds, method.upperbounds)

end # end of module SMART
