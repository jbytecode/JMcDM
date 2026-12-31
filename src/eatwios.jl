module EATWIOS

export eatwios, EATWIOSMethod, EATWIOSResult

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm


struct EATWIOSMethod <: MCDMMethod
    satisficing::Union{Nothing,Vector}
end

EATWIOSMethod() = EATWIOSMethod(nothing)


struct EATWIOSResult <: MCDMResult
    decisionMatrix::Matrix
    weights::Vector
    normalizedDecisionMatrix::Matrix
    distances::Matrix
    scores::Vector
    ranking::Vector{Int64}
    bestIndex::Int64
end


function vectornormalize(column)
    len = sqrt(sum(column .^ 2))
    return iszero(len) ? zeros(length(column)) : column ./ len
end

# The outputs that reach the satisficing level are equally good
normalizeoutput(column, level) = level === nothing ? vectornormalize(column) : min.(column ./ level, 1)

# The inputs that do not exceed the satisficing level are equally good
normalizeinput(column, level) = vectornormalize(level === nothing ? column : max.(column ./ level, 1))


"""
    eatwios(decisionMat, weights, fns; satisficing)

Apply EATWIOS (Efficiency Analysis Technique With Input and Output Satisficing) method for a given matrix, weights, and 
criteria types. 

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of nonnegative values for n alternatives (decision making units) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights.
 - `fns::Array{<:Function, 1}`: m-vector of functions. The criteria with minimum are the inputs and the criteria with maximum are 
   the outputs. At least one input and one output are required.
 - `satisficing::Vector`: Optional m-vector of the satisficing levels. The element of a criterion without a satisficing level 
   is `nothing`. The default is `nothing`, that is, none of the criteria has a satisficing level.

# Description 
eatwios() applies the EATWIOS method to rank n alternatives subject to m criteria. The score of an alternative is the weighted sum 
of the output scores divided by the weighted sum of the input scores. The outputs that are greater than the satisficing level and 
the inputs that are less than the satisficing level do not have an additional effect. The alternative with the 
highest score is the best one.

The method is the same as EATWOS (Efficiency Analysis Technique With Output Satisficing) if none of the inputs has a 
satisficing level.

The weights of the inputs and the weights of the outputs sum up to 1 separately in the literature. If they sum up to 
1 together, all of the scores are multiplied by the same number and the ranking does not change.

# Output 
- `::EATWIOSResult`: EATWIOSResult object that holds multiple outputs including scores and best index.

# Examples
```julia-repl
julia> decisionMat = [
           0.1958 98.8 95
           0.1881 99.2 93
           0.2204 100 100
           0.2081 97.9 100
           0.2118 97.7 97
           0.2096 98.8 96
       ];

julia> weights = [1, 0.5, 0.5];

julia> fns = [minimum, maximum, maximum];

julia> result = eatwios(decisionMat, weights, fns);

julia> result.ranking
6-element Vector{Int64}:
 2
 1
 4
 6
 5
 3

julia> result = eatwios(decisionMat, weights, fns, satisficing = [0.21, nothing, 95]);

julia> result.bestIndex
4
```

# References
Peters, Malte L., and Stephan Zelewski. "Efficiency analysis under consideration of satisficing levels for output quantities." 
Proceedings of the 17th Annual Conference of the Production and Operations Management Society (POMS), 2006.

Peters, Malte L., Stephan Zelewski, and Anne S. Bruns. "Extended version of EATWOS concerning satisficing levels for input quantities." 
Pioneering Supply Chain Design, Eul Verlag, 2012. 303-318.
"""
function eatwios(
    decisionMat::Matrix,
    weights::Vector{<:Real},
    fns::Array{F,1};
    satisficing::Union{Nothing,Vector} = nothing,
)::EATWIOSResult where {F<:Function}

    n, m = size(decisionMat)
    levels = satisficing === nothing ? fill(nothing, m) : satisficing

    length(weights) == m || throw(ArgumentError("the length of the weights must be equal to the number of criteria"))
    length(fns) == m || throw(ArgumentError("the length of fns must be equal to the number of criteria"))
    length(levels) == m || throw(ArgumentError("the length of satisficing must be equal to the number of criteria"))
    all(f -> f == maximum || f == minimum, fns) || throw(ArgumentError("the functions must be either maximum or minimum"))
    all(>=(0), decisionMat) || throw(ArgumentError("the values of the criteria must not be negative"))
    all(level -> level === nothing || level > 0, levels) || throw(ArgumentError("the satisficing levels must be positive"))

    inputs = findall(==(minimum), fns)
    outputs = findall(==(maximum), fns)

    isempty(inputs) && throw(ArgumentError("at least one input, a criterion with minimum, is required"))
    isempty(outputs) && throw(ArgumentError("at least one output, a criterion with maximum, is required"))

    normalizedMat = zeros(Float64, n, m)
    distances = zeros(Float64, n, m)

    for j in inputs
        normalizedMat[:, j] = normalizeinput(decisionMat[:, j], levels[j])
        distances[:, j] = 1 .+ normalizedMat[:, j] .- minimum(normalizedMat[:, j])
    end

    for j in outputs
        normalizedMat[:, j] = normalizeoutput(decisionMat[:, j], levels[j])
        distances[:, j] = 1 .- (maximum(normalizedMat[:, j]) .- normalizedMat[:, j])
    end

    scores = (distances[:, outputs] * weights[outputs]) ./ (distances[:, inputs] * weights[inputs])

    ranking = sortperm(scores, rev = true)

    return EATWIOSResult(decisionMat, weights, normalizedMat, distances, scores, ranking, first(ranking))
end


"""
    eatwios(setting; satisficing)

Apply EATWIOS method for a given matrix, weights, and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `satisficing::Vector`: Optional m-vector of the satisficing levels.

# Output 
- `::EATWIOSResult`: EATWIOSResult object that holds multiple outputs including scores and best index.
"""
function eatwios(setting::MCDMSetting; satisficing::Union{Nothing,Vector} = nothing)::EATWIOSResult
    eatwios(setting.df, setting.weights, setting.fns, satisficing = satisficing)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::EATWIOSMethod) where {F<:Function} =
    eatwios(df, w, fns, satisficing = method.satisficing)

end # end of module EATWIOS
