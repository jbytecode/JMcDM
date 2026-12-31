module ELECTRE3

export electre3, Electre3Method, Electre3Result

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm, ..lowerisbetter
import ..Outranking
import ..Utilities


defaultcutoff(x) = 0.3 - 0.15 * x

struct Electre3Method <: MCDMMethod
    qs::Vector
    ps::Vector
    vs::Union{Nothing,Vector}
    s::Function
end

Electre3Method(qs, ps; vs = nothing, s = defaultcutoff) = Electre3Method(qs, ps, vs, s)

struct Electre3Result <: MCDMResult
    decisionMatrix::Matrix
    weights::Array{Float64,1}
    concordance::Matrix
    credibility::Matrix
    descending::Vector{Int64}
    ascending::Vector{Int64}
    relations::Matrix{Symbol}
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


# A threshold is either a constant or a function of the performance
threshold(t::Real, performance) = t
threshold(t::Function, performance) = t(performance)

function indices(decisionMat::Matrix, w::Vector, fns, qs, ps, vs)
    n, m = size(decisionMat)
    benefits = Outranking.benefitmatrix(decisionMat, fns)

    concordance = ones(n, n)
    credibility = ones(n, n)
    for a = 1:n, b = 1:n
        a == b && continue
        partial = zeros(m)
        discordance = zeros(m)
        for j = 1:m
            q = threshold(qs[j], decisionMat[a, j])
            p = threshold(ps[j], decisionMat[a, j])
            v = isnothing(vs) ? Inf : threshold(vs[j], decisionMat[a, j])
            0 <= q <= p <= v || throw(ArgumentError("The thresholds must satisfy 0 <= q <= p <= v"))

            # Advantage of b over a
            advantage = benefits[b, j] - benefits[a, j]
            partial[j] = advantage <= q ? 1 : advantage >= p ? 0 : (p - advantage) / (p - q)
            discordance[j] = advantage <= p ? 0 : advantage >= v ? 1 : isinf(v) ? 0 : (advantage - p) / (v - p)
        end
        # The sum of the weights can be slightly different from 1
        total = min(sum(w .* partial), 1.0)
        concordance[a, b] = total
        credibility[a, b] = total * prod((1 - x) / (1 - total) for x in discordance if x > total; init = 1.0)
    end
    return concordance, credibility
end


# Qualification of the alternatives in the subset: the number of the alternatives outranked minus the number of the ones that outrank
function qualifications(credibility::Matrix, subset::Vector{Int}, level::Real, s::Function)::Vector{Int}
    tol = Outranking.TOLERANCE
    function outranks(a, b)
        x = credibility[a, b]
        return a != b && x > level + tol && x > credibility[b, a] + s(x) + tol
    end
    return [count(b -> outranks(a, b), subset) - count(b -> outranks(b, a), subset) for a in subset]
end

# One distillation. `select` is maximum for the descending and minimum for the ascending distillation
function distill(credibility::Matrix, subset::Vector{Int}, s::Function, select::Function)::Vector{Int}
    pairs(set) = [credibility[a, b] for a in set for b in set if a != b]

    length(subset) == 1 && return subset
    level = maximum(pairs(subset))
    while length(subset) > 1 && level > 0
        cutoff = s(level)
        cutoff >= 0 || throw(ArgumentError("The values of s must be nonnegative"))
        level = maximum(filter(<(level - cutoff - Outranking.TOLERANCE), pairs(subset)); init = 0.0)
        q = qualifications(credibility, subset, level, s)
        subset = subset[q.==select(q)]
    end
    return subset
end

# The final distillates in the order of selection
function distillation(credibility::Matrix, s::Function, select::Function)::Vector{Vector{Int}}
    result = Vector{Int}[]
    remaining = collect(axes(credibility, 1))
    while !isempty(remaining)
        class = distill(credibility, remaining, s, select)
        push!(result, class)
        remaining = setdiff(remaining, class)
    end
    return result
end

# The ranks in the descending and the ascending rankings
distillationranks(credibility::Matrix, s::Function) = (
    Outranking.classranks(distillation(credibility, s, maximum)),
    Outranking.classranks(reverse(distillation(credibility, s, minimum))),
)


"""
        electre3(decisionMat, weights, fns, qs, ps; vs, s)

Apply ELECTRE III (ELimination Et Choix Traduisant la REalité) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `qs::Vector`: m-vector of the indifference thresholds.
 - `ps::Vector`: m-vector of the preference thresholds.
 - `vs::Vector`: Optional m-vector of the veto thresholds. `Inf` can be used for the criteria without veto. The default is no veto.
 - `s::Function`: Optional discrimination threshold of the distillations. The default is `x -> 0.3 - 0.15x`.

The elements of `qs`, `ps`, and `vs` are either numbers or functions of the performance of the alternative that is tested for 
outranking the other, e.g. `x -> 0.1x` for a threshold of 10%. They must satisfy 0 <= q <= p <= v.

# Description 
The concordance of (a, b) on a criterion is 1 if the advantage of b over a is not greater than the indifference threshold, 0 if 
it is not less than the preference threshold, and linear between them. The credibility of the statement "a is at least as good as b" 
is the weighted mean of these values, reduced by the criteria on which the advantage of b exceeds the preference threshold and is 
close to the veto threshold. 

The descending and the ascending distillations rank the alternatives using the credibility matrix, starting from the best and the 
worst alternatives, respectively. The partial ranking in `relations` is the intersection of the two rankings. The element (i, j) is 
`:P` if i is preferred to j, `:N` if j is preferred to i, `:I` if they are indifferent, and `:R` if they are incomparable, that is, 
the two rankings contradict. The scores are the sums of the two ranks, so the alternative with the lowest score is the best.

# Output 
- `::Electre3Result`: Electre3Result object that holds multiple outputs including the credibility matrix, the ranks in the 
  `descending` and `ascending` rankings, relations, scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [100 15 7; 120 25 9; 90 12 4; 110 14 8];

julia> weights = [0.4, 0.3, 0.3];

julia> fns = [minimum, maximum, maximum];

julia> result = electre3(decmat, weights, fns, [x -> 0.05x, 1, 1], [x -> 0.1x, 3, 2], vs = [x -> 0.5x, 12, 6]);

julia> round.(result.credibility, digits = 2)
4×4 Matrix{Float64}:
 1.0   0.15  0.6  1.0
 0.6   1.0   0.6  0.73
 0.4   0.0   1.0  0.55
 0.67  0.26  0.6  1.0

julia> result.ranking
4-element Vector{Int64}:
 1
 2
 3
 4
```

# References
Roy, Bernard. "ELECTRE III: un algorithme de classements fondé sur une représentation floue des préférences en présence de critères 
multiples." Cahiers du Centre d'Études de Recherche Opérationnelle 20.1 (1978): 3-24.

Wang, Xiaoting, and Evangelos Triantaphyllou. "Ranking irregularities when evaluating alternatives by using some ELECTRE methods." 
Omega 36.1 (2008): 45-63. https://doi.org/10.1016/j.omega.2005.12.003
"""
function electre3(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1},
    qs::Vector,
    ps::Vector;
    vs::Union{Nothing,Vector} = nothing,
    s::Function = defaultcutoff,
)::Electre3Result where {F<:Function}

    m = size(decisionMat, 2)
    length(qs) == length(ps) == m && (isnothing(vs) || length(vs) == m) ||
        throw(ArgumentError("The thresholds must have an element for each criterion"))

    w = Utilities.unitize(weights)

    concordance, credibility = indices(decisionMat, w, fns, qs, ps, vs)

    descending, ascending = distillationranks(credibility, s)

    scores = descending .+ ascending
    ranking = sortperm(scores)

    return Electre3Result(
        decisionMat,
        w,
        concordance,
        credibility,
        descending,
        ascending,
        Outranking.intersection(descending, ascending),
        scores,
        ranking,
        first(ranking),
    )
end


"""
        electre3(setting, qs, ps; vs, s)

Apply ELECTRE III (ELimination Et Choix Traduisant la REalité) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `qs::Vector`: m-vector of the indifference thresholds.
 - `ps::Vector`: m-vector of the preference thresholds.
 - `vs::Vector`: Optional m-vector of the veto thresholds.
 - `s::Function`: Optional discrimination threshold of the distillations.

# Output 
- `::Electre3Result`: Electre3Result object that holds multiple outputs including scores, ranking, and best index.
"""
function electre3(setting::MCDMSetting, qs::Vector, ps::Vector; kwargs...)::Electre3Result
    electre3(setting.df, setting.weights, setting.fns, qs, ps; kwargs...)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::Electre3Method) where {F<:Function} =
    electre3(df, w, fns, method.qs, method.ps, vs = method.vs, s = method.s)

lowerisbetter(::Electre3Method) = true

end # end of module ELECTRE3
