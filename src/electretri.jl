module ELECTRETRI

export electretrib, ElectreTriBResult
export electretric, ElectreTriCResult

import ..MCDMResult, ..MCDMSetting
import ..Outranking
import ..Utilities


struct ElectreTriBResult <: MCDMResult
    decisionMatrix::Matrix
    profiles::Vector{Matrix}
    weights::Array{Float64,1}
    credibility::Matrix{Float64}
    profileCredibility::Matrix{Float64}
    relations::Matrix{Symbol}
    pessimisticCategories::Vector{Int64}
    optimisticCategories::Vector{Int64}
end

struct ElectreTriCResult <: MCDMResult
    decisionMatrix::Matrix
    profiles::Vector{Matrix}
    weights::Array{Float64,1}
    credibility::Matrix{Float64}
    profileCredibility::Matrix{Float64}
    relations::Matrix{Symbol}
    descendingCategories::Vector{Int64}
    ascendingCategories::Vector{Int64}
end


# One set of profiles for each bound or category
profilesets(profiles::Matrix) = Matrix[profiles[h:h, :] for h in axes(profiles, 1)]
profilesets(profiles::Vector{<:Matrix}) = Vector{Matrix}(profiles)

# The thresholds are given for the criteria, or separately for each set of profiles (row) and criterion
thresholdof(ts::Vector, h, j, value) = Outranking.threshold(ts[j], value)
thresholdof(ts::Matrix, h, j, value) = Outranking.threshold(ts[h, j], value)

checksize(ts::Vector, k, m) = length(ts) == m
checksize(ts::Matrix, k, m) = size(ts) == (k, m)


struct Comparison
    weights::Vector{Float64}
    sets::Vector{Matrix}
    # The profiles in which the higher values are better
    benefits::Vector{Matrix}
    # The credibility of "the alternative is at least as good as the profile" and of the reverse, for each set
    forward::Vector{Matrix{Float64}}
    backward::Vector{Matrix{Float64}}
    # The credibility of "the profile in the set h + 1 is at least as good as the profile in the set h"
    between::Vector{Matrix{Float64}}
    # The credibility of "the first profile is at least as good as the second one" in the same set
    within::Vector{Matrix{Float64}}
end

function compare(decisionMat::Matrix, sets::Vector{Matrix}, weights, fns, qs, ps, vs, lambda)::Comparison
    0.5 <= lambda <= 1 || throw(ArgumentError("lambda must be between 0.5 and 1"))

    m = size(decisionMat, 2)
    k = length(sets)

    k > 0 && all(set -> size(set, 1) > 0, sets) || throw(ArgumentError("At least one profile is required"))
    all(set -> size(set, 2) == m, sets) || throw(ArgumentError("The profiles must have a value for each criterion"))
    checksize(qs, k, m) && checksize(ps, k, m) && (isnothing(vs) || checksize(vs, k, m)) ||
        throw(ArgumentError("The thresholds must have an element for each criterion"))

    w = Utilities.unitize(weights)
    alternatives = Outranking.benefitmatrix(decisionMat, fns)
    benefits = Matrix[Outranking.benefitmatrix(set, fns) for set in sets]

    # The credibility of the rows of a over the profiles of the set h, and of the profiles over the rows
    function credibilities(a, h)
        forward = zeros(size(a, 1), size(sets[h], 1))
        backward = copy(forward)
        for r in axes(sets[h], 1)
            values = sets[h][r, :]
            q = [thresholdof(qs, h, j, values[j]) for j = 1:m]
            p = [thresholdof(ps, h, j, values[j]) for j = 1:m]
            v = [isnothing(vs) ? Inf : thresholdof(vs, h, j, values[j]) for j = 1:m]
            for i in axes(a, 1)
                forward[i, r] = Outranking.pairindices(a[i, :], benefits[h][r, :], w, q, p, v)[2]
                backward[i, r] = Outranking.pairindices(benefits[h][r, :], a[i, :], w, q, p, v)[2]
            end
        end
        return forward, backward
    end

    results = [credibilities(alternatives, h) for h = 1:k]
    return Comparison(
        w,
        sets,
        benefits,
        first.(results),
        last.(results),
        [first(credibilities(benefits[h+1], h)) for h = 1:k-1],
        [first(credibilities(benefits[h], h)) for h = 1:k],
    )
end

accepted(x, lambda) = x >= lambda - Outranking.TOLERANCE

dominates(a, b) = all(a .>= b)

relation(outranks::Bool, outranked::Bool) = outranks ? (outranked ? :I : :P) : (outranked ? :N : :R)

# The largest credibility for the profiles of each set
largest(credibilities::Vector{Matrix{Float64}}) = reduce(hcat, [vec(maximum(c, dims = 2)) for c in credibilities])


"""
        electretrib(decisionMat, profiles, weights, fns, qs, ps; vs, lambda = 0.75)

Apply ELECTRE Tri-B (also known as ELECTRE TRI) or ELECTRE Tri-nB method, which assign the alternatives to ordered categories using
limiting profiles.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `profiles`: Profiles that separate the categories, ordered from the best to the worst. k bounds separate k + 1 categories. The 
   bounds of the best and the worst categories at the ends are not given, unlike `flowsort`. It is either
    - a k × m matrix with a profile for each bound (ELECTRE Tri-B), or 
    - a k-vector of matrices with m columns, each of which holds one or more profiles of the same bound (ELECTRE Tri-nB).
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `qs`: Indifference thresholds.
 - `ps`: Preference thresholds.
 - `vs`: Optional veto thresholds. `Inf` can be used for the criteria without veto. The default is no veto.
 - `lambda::Real`: Optional cutting level between 0.5 and 1.

Each of `qs`, `ps`, and `vs` is either an m-vector or a k × m matrix with separate thresholds for the bounds. The elements are 
numbers or functions of the value of the profile, e.g. `x -> 0.1x` for a threshold of 10%. They must satisfy 0 <= q <= p <= v.

# Description 
Each alternative is compared only with the profiles, so its category does not depend on the other alternatives. The first category 
is the best. The credibility of the statements "the alternative is at least as good as the profile" and "the profile is at least as 
good as the alternative" are calculated as in `electre3`. A statement is accepted if its credibility is at least `lambda`. 

The element (i, h) of `relations` is `:P` if the alternative i is preferred to the bound h, `:N` if the bound is preferred, `:I` 
if they are indifferent, and `:R` if they are incomparable. If a bound has more than one profile, the alternative outranks the bound 
if it outranks at least one of the profiles and none of them is preferred to the alternative. The reverse is defined similarly.

 - The pessimistic (pseudo-conjunctive) procedure assigns an alternative to the best category whose lower bound is outranked by the 
   alternative. 
 - The optimistic (pseudo-disjunctive) procedure assigns an alternative to the worst category whose upper bound is preferred to 
   the alternative. 

# Output 
- `::ElectreTriBResult`: ElectreTriBResult object that holds multiple outputs including `pessimisticCategories` and 
  `optimisticCategories`. If a bound has more than one profile, the largest credibility is given in `credibility` and 
  `profileCredibility`.

# Examples
```julia-repl
julia> decmat = [75 67 85 82 90; 28 35 70 90 95; 45 60 55 68 60];

julia> profiles = [70 75 80 75 85; 50 48 55 55 60];

julia> weights = fill(0.2, 5);

julia> fns = fill(maximum, 5);

julia> result = electretrib(decmat, profiles, weights, fns, fill(5, 5), fill(10, 5), vs = fill(30, 5));

julia> result.relations
3×2 Matrix{Symbol}:
 :I  :P
 :R  :R
 :N  :P

julia> [result.pessimisticCategories result.optimisticCategories]
3×2 Matrix{Int64}:
 1  1
 3  1
 2  2
```

# References
Mousseau, Vincent, Roman Slowinski, and Piotr Zielniewicz. "ELECTRE TRI 2.0a: Methodological guide and user's manual." 
Document du LAMSADE 111, Université Paris-Dauphine (1999).

Fernández, Eduardo, et al. "ELECTRE TRI-nB: A new multiple criteria ordinal classification method." European Journal of Operational 
Research 263.1 (2017): 214-224. https://doi.org/10.1016/j.ejor.2017.04.048

Bouyssou, Denis, Thierry Marchant, and Marc Pirlot. "A theoretical look at ELECTRE TRI-nB and related sorting models." 
arXiv:2008.09484 (2020). https://arxiv.org/abs/2008.09484
"""
function electretrib(
    decisionMat::Matrix,
    profiles::Union{Matrix,Vector{<:Matrix}},
    weights::Array{Float64,1},
    fns::Array{F,1},
    qs::Union{Vector,Matrix},
    ps::Union{Vector,Matrix};
    vs::Union{Nothing,Vector,Matrix} = nothing,
    lambda::Real = 0.75,
)::ElectreTriBResult where {F<:Function}

    sets = profilesets(profiles)
    c = compare(decisionMat, sets, weights, fns, qs, ps, vs, lambda)
    k = length(sets)

    if profiles isa Matrix
        Utilities.checkprofiles(profiles, fns, size(decisionMat, 2))
    end
    for h = 1:k-1
        better, worse = eachrow(c.benefits[h]), eachrow(c.benefits[h+1])
        all(b -> any(a -> dominates(a, b), better), worse) && all(a -> any(b -> dominates(a, b), worse), better) ||
            throw(ArgumentError("The bounds must be ordered from the best to the worst"))
    end
    for x in c.within
        any(accepted.(x, lambda) .& .!accepted.(x', lambda)) &&
            throw(ArgumentError("A profile must not be preferred to another profile of the same bound"))
    end

    # The first set outranks the second one if there is at least one accepted statement and no preference in the reverse direction
    outranksset(x, y) = any(x) && !any(y .& .!x)

    relations = [
        begin
            x = accepted.(c.forward[h][i, :], lambda)
            y = accepted.(c.backward[h][i, :], lambda)
            relation(outranksset(x, y), outranksset(y, x))
        end for i in axes(decisionMat, 1), h = 1:k
    ]

    # The category h is above the bound h, and the category h + 1 is below it
    pessimistic = [something(findfirst(in((:P, :I)), row), k + 1) for row in eachrow(relations)]
    optimistic = [something(findlast(==(:N), row), 0) + 1 for row in eachrow(relations)]

    return ElectreTriBResult(
        decisionMat,
        sets,
        c.weights,
        largest(c.forward),
        largest(c.backward),
        relations,
        pessimistic,
        optimistic,
    )
end


"""
        electretrib(setting, profiles, qs, ps; vs, lambda = 0.75)

Apply ELECTRE Tri-B (also known as ELECTRE TRI) or ELECTRE Tri-nB method, which assign the alternatives to ordered categories using
limiting profiles.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `profiles`: Matrix of the profiles or vector of the matrices of the profiles that separate the categories, ordered from the best 
   to the worst.
 - `qs`: Indifference thresholds.
 - `ps`: Preference thresholds.
 - `vs`: Optional veto thresholds.
 - `lambda::Real`: Optional cutting level between 0.5 and 1.

# Output 
- `::ElectreTriBResult`: ElectreTriBResult object that holds multiple outputs including `pessimisticCategories` and 
  `optimisticCategories`.
"""
function electretrib(
    setting::MCDMSetting,
    profiles::Union{Matrix,Vector{<:Matrix}},
    qs::Union{Vector,Matrix},
    ps::Union{Vector,Matrix};
    kwargs...,
)::ElectreTriBResult
    electretrib(setting.df, profiles, setting.weights, setting.fns, qs, ps; kwargs...)
end


"""
        electretric(decisionMat, profiles, weights, fns, qs, ps; vs, lambda = 0.75)

Apply ELECTRE Tri-C or ELECTRE Tri-nC method, which assign the alternatives to ordered categories using characteristic (central) 
profiles.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `profiles`: Typical elements of the k categories, ordered from the best to the worst. It is either
    - a k × m matrix with a profile for each category (ELECTRE Tri-C), or 
    - a k-vector of matrices with m columns, each of which holds one or more profiles of the same category (ELECTRE Tri-nC).
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `qs`: Indifference thresholds.
 - `ps`: Preference thresholds.
 - `vs`: Optional veto thresholds. `Inf` can be used for the criteria without veto. The default is no veto.
 - `lambda::Real`: Optional credibility level between 0.5 and 1.

The thresholds are given as in `electretrib`, where the rows of the matrices are for the categories.

# Description 
Each alternative is compared only with the profiles, so its category does not depend on the other alternatives. The first category 
is the best. The credibilities are calculated as in `electretrib`. If a category has more than one profile, the largest credibility 
is used. The similarity of an alternative and a category is the smaller of the credibilities in the two directions.

 - The descending rule finds the best category outranked by the alternative and selects this category or the one above it. 
 - The ascending rule finds the worst category that outranks the alternative and selects this category or the one below it. 

In both of the rules, the category that is found first is selected only if it is more similar to the alternative than the other one. 
The two rules must be used together. If they select different categories, the alternative can be assigned to any category in this range.

# Output 
- `::ElectreTriCResult`: ElectreTriCResult object that holds multiple outputs including `descendingCategories` and 
  `ascendingCategories`.

# Examples
```julia-repl
julia> decmat = [16 15 40; 45 92 85; 15 30 40; 35 70 60];

julia> profiles = [45 90 80; 25 50 60; 5 10 20];

julia> weights = [0.5, 0.3, 0.2];

julia> fns = fill(maximum, 3);

julia> result = electretric(decmat, profiles, weights, fns, [4, 10, 10], [8, 15, 15], lambda = 0.6);

julia> [result.descendingCategories result.ascendingCategories]
4×2 Matrix{Int64}:
 3  3
 1  1
 2  3
 2  2
```

# References
Almeida-Dias, Juscelino, José Rui Figueira, and Bernard Roy. "Electre Tri-C: A multiple criteria sorting method based on 
characteristic reference actions." European Journal of Operational Research 204.3 (2010): 565-580. 
https://doi.org/10.1016/j.ejor.2009.10.018

Almeida-Dias, Juscelino, José Rui Figueira, and Bernard Roy. "A multiple criteria sorting method where each category is characterized 
by several reference actions: The Electre Tri-nC method." European Journal of Operational Research 217.3 (2012): 567-579. 
https://doi.org/10.1016/j.ejor.2011.09.047
"""
function electretric(
    decisionMat::Matrix,
    profiles::Union{Matrix,Vector{<:Matrix}},
    weights::Array{Float64,1},
    fns::Array{F,1},
    qs::Union{Vector,Matrix},
    ps::Union{Vector,Matrix};
    vs::Union{Nothing,Vector,Matrix} = nothing,
    lambda::Real = 0.75,
)::ElectreTriCResult where {F<:Function}

    sets = profilesets(profiles)
    c = compare(decisionMat, sets, weights, fns, qs, ps, vs, lambda)
    k = length(sets)

    k > 1 || throw(ArgumentError("At least two categories are required"))
    for h = 1:k-1
        all(dominates(a, b) for a in eachrow(c.benefits[h]), b in eachrow(c.benefits[h+1])) ||
            throw(ArgumentError("The profiles must be ordered from the best to the worst in all of the criteria"))
        all(<(1 - Outranking.TOLERANCE), c.between[h]) ||
            throw(ArgumentError("The profiles of the consecutive categories must be different with respect to the thresholds"))
    end

    credibility = largest(c.forward)
    profilecredibility = largest(c.backward)
    outranks = accepted.(credibility, lambda)
    outranked = accepted.(profilecredibility, lambda)
    similarity = min.(credibility, profilecredibility)

    # The category h if it is more similar than its neighbor
    choose(i, h, neighbor) =
        !(neighbor in 1:k) || similarity[i, h] > similarity[i, neighbor] + Outranking.TOLERANCE ? h : neighbor

    n = size(decisionMat, 1)
    descending = map(1:n) do i
        h = findfirst(outranks[i, :])
        isnothing(h) ? k : choose(i, h, h - 1)
    end
    ascending = map(1:n) do i
        h = findlast(outranked[i, :])
        isnothing(h) ? 1 : choose(i, h, h + 1)
    end

    return ElectreTriCResult(
        decisionMat,
        sets,
        c.weights,
        credibility,
        profilecredibility,
        relation.(outranks, outranked),
        descending,
        ascending,
    )
end


"""
        electretric(setting, profiles, qs, ps; vs, lambda = 0.75)

Apply ELECTRE Tri-C or ELECTRE Tri-nC method, which assign the alternatives to ordered categories using characteristic (central) 
profiles.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `profiles`: Matrix of the profiles or vector of the matrices of the profiles of the categories, ordered from the best to the worst.
 - `qs`: Indifference thresholds.
 - `ps`: Preference thresholds.
 - `vs`: Optional veto thresholds.
 - `lambda::Real`: Optional credibility level between 0.5 and 1.

# Output 
- `::ElectreTriCResult`: ElectreTriCResult object that holds multiple outputs including `descendingCategories` and 
  `ascendingCategories`.
"""
function electretric(
    setting::MCDMSetting,
    profiles::Union{Matrix,Vector{<:Matrix}},
    qs::Union{Vector,Matrix},
    ps::Union{Vector,Matrix};
    kwargs...,
)::ElectreTriCResult
    electretric(setting.df, profiles, setting.weights, setting.fns, qs, ps; kwargs...)
end

end # end of module ELECTRETRI
