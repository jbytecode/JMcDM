module ELECTRE2

export electre2, Electre2Method, Electre2Result

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm, ..lowerisbetter
import ..Outranking
import ..Utilities


struct Electre2Method <: MCDMMethod
    c::NTuple{3,Float64}
    d::NTuple{2,Float64}
    scales::Union{Nothing,Vector{Float64}}
end

Electre2Method(; c = (0.65, 0.75, 0.85), d = (0.25, 0.5), scales = nothing) = Electre2Method(c, d, scales)

struct Electre2Result <: MCDMResult
    decisionMatrix::Matrix
    weights::Array{Float64,1}
    concordance::Matrix
    discordance::Matrix
    strong::Matrix{Bool}
    weak::Matrix{Bool}
    descending::Vector{Int64}
    ascending::Vector{Int64}
    relations::Matrix{Symbol}
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


# The successive classes of the alternatives, starting from the ones that are not outranked
function classes(strong::AbstractMatrix{Bool}, weak::AbstractMatrix{Bool})::Vector{Vector{Int}}
    result = Vector{Int}[]
    remaining = collect(axes(strong, 1))
    while !isempty(remaining)
        candidates = Outranking.undominated(strong, remaining)
        class = Outranking.undominated(weak, candidates)
        push!(result, class)
        remaining = setdiff(remaining, class)
    end
    return result
end


"""
        electre2(decisionMat, weights, fns; c = (0.65, 0.75, 0.85), d = (0.25, 0.5), scales)

Apply ELECTRE II (ELimination Et Choix Traduisant la REalité) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `c::Tuple`: Optional concordance thresholds in increasing order.
 - `d::Tuple`: Optional discordance thresholds in increasing order.
 - `scales::Vector`: Optional m-vector of the lengths of the scales that divide the differences in the discordance index. The 
   default is the range of each criterion. If all of the criteria are measured on the same scale, the same length can be given for 
   each of them.

# Description 
The concordance and the discordance are defined as in `electre1`. If the concordance of (i, j) is not less than the concordance of 
(j, i), then

 - i strongly outranks j if the concordance is at least `c[3]` and the discordance is at most `d[2]`, or the concordance is at least 
   `c[2]` and the discordance is at most `d[1]`.
 - i weakly outranks j if the concordance is at least `c[2]` and the discordance is at most `d[2]`, or the concordance is at least 
   `c[1]` and the discordance is at most `d[1]`.

The descending ranking repeatedly selects the alternatives that are not strongly outranked by the remaining ones, using the weak 
relation to separate them. The ascending ranking starts from the worst alternatives, which do not outrank the others. The 
alternatives on a circuit are considered as equivalent.

The partial ranking in `relations` is the intersection of the two rankings. The element (i, j) is `:P` if i is preferred to j, `:N` 
if j is preferred to i, `:I` if they are indifferent, and `:R` if they are incomparable, that is, the two rankings contradict. The 
scores are the sums of the two ranks, so the alternative with the lowest score is the best.

# Output 
- `::Electre2Result`: Electre2Result object that holds multiple outputs including the ranks in the `descending` and `ascending` 
  rankings, relations, scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [1 2 1 5 2 2 4; 3 5 3 5 3 3 3; 3 5 3 5 3 2 2; 1 2 2 5 1 1 1; 1 1 3 5 4 1 5];

julia> weights = [0.078, 0.118, 0.157, 0.314, 0.235, 0.039, 0.059];

julia> fns = fill(maximum, 7);

julia> result = electre2(decmat, weights, fns, scales = fill(4, 7));

julia> [result.descending result.ascending]
5×2 Matrix{Int64}:
 4  4
 1  1
 3  2
 5  5
 1  2

julia> result.ranking
5-element Vector{Int64}:
 2
 5
 3
 1
 4
```

# References
Roy, Bernard, and Patrice Bertier. "La méthode ELECTRE II: une application au média-planning." In: Ross, M. (Ed.), OR'72. 
North-Holland (1973): 291-302.

Wang, Xiaoting, and Evangelos Triantaphyllou. "Ranking irregularities when evaluating alternatives by using some ELECTRE methods." 
Omega 36.1 (2008): 45-63. https://doi.org/10.1016/j.omega.2005.12.003
"""
function electre2(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    c::NTuple{3,Real} = (0.65, 0.75, 0.85),
    d::NTuple{2,Real} = (0.25, 0.5),
    scales::Union{Nothing,Vector{<:Real}} = nothing,
)::Electre2Result where {F<:Function}

    0 <= c[1] <= c[2] <= c[3] <= 1 && 0 <= d[1] <= d[2] <= 1 ||
        throw(ArgumentError("The thresholds must be between 0 and 1 in increasing order"))

    benefits = Outranking.benefitmatrix(decisionMat, fns)
    w = Utilities.unitize(weights)

    concordance = Outranking.concordance(benefits, w)
    discordance = Outranking.discordance(benefits, Outranking.criterionscales(benefits, scales))

    tol = Outranking.TOLERANCE
    passes(climit, dlimit) = (concordance .>= climit - tol) .& (discordance .<= dlimit + tol)

    allowed = concordance .>= concordance' .- tol
    for i in axes(allowed, 1)
        allowed[i, i] = false
    end

    strong = allowed .& (passes(c[3], d[2]) .| passes(c[2], d[1]))
    weak = allowed .& (passes(c[2], d[2]) .| passes(c[1], d[1]))

    descending = Outranking.classranks(classes(strong, weak))
    ascending = Outranking.classranks(reverse(classes(strong', weak')))

    scores = descending .+ ascending
    ranking = sortperm(scores)

    return Electre2Result(
        decisionMat,
        w,
        concordance,
        discordance,
        strong,
        weak,
        descending,
        ascending,
        Outranking.intersection(descending, ascending),
        scores,
        ranking,
        first(ranking),
    )
end


"""
        electre2(setting; c = (0.65, 0.75, 0.85), d = (0.25, 0.5), scales)

Apply ELECTRE II (ELimination Et Choix Traduisant la REalité) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `c::Tuple`: Optional concordance thresholds in increasing order.
 - `d::Tuple`: Optional discordance thresholds in increasing order.
 - `scales::Vector`: Optional m-vector of the lengths of the scales of the criteria.

# Output 
- `::Electre2Result`: Electre2Result object that holds multiple outputs including scores, ranking, and best index.
"""
function electre2(setting::MCDMSetting; kwargs...)::Electre2Result
    electre2(setting.df, setting.weights, setting.fns; kwargs...)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::Electre2Method) where {F<:Function} =
    electre2(df, w, fns, c = method.c, d = method.d, scales = method.scales)

lowerisbetter(::Electre2Method) = true

end # end of module ELECTRE2
