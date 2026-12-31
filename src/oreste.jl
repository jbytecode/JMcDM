module ORESTE

export oreste, ORESTEMethod, ORESTEResult

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm, ..lowerisbetter


struct ORESTEMethod <: MCDMMethod
    R::Real
    alpha::Real
    beta::Union{Nothing,Real}
    gamma::Union{Nothing,Real}
    cstar::Union{Nothing,Real}
end

ORESTEMethod(; R::Real = 1, alpha::Real = 0.5, beta = nothing, gamma = nothing, cstar = nothing) =
    ORESTEMethod(R, alpha, beta, gamma, cstar)


struct ORESTEResult <: MCDMResult
    decisionMatrix::Matrix
    weights::Vector
    criteriaRanks::Vector
    alternativeRanks::Matrix
    projections::Matrix
    globalRanks::Matrix
    preferenceIntensities::Matrix
    relations::Matrix{Char}
    scores::Vector
    ranking::Vector{Int64}
    bestIndex::Int64
end


# Besson ranks: the smallest value has the rank of 1 and the equal values have the mean of their ranks
bessonrank(values) = [count(<(v), values) + (count(==(v), values) + 1) / 2 for v in values]


function projection(criterionrank, alternativerank, R, alpha)
    if R == Inf
        return max(criterionrank, alternativerank)
    elseif R == -Inf
        return min(criterionrank, alternativerank)
    end
    # The values that are equal in theory must be equal to have the same rank
    return round((alpha * criterionrank^R + (1 - alpha) * alternativerank^R)^(1 / R), digits = 10)
end


function relation(ab, ba, beta, gamma, cstar)
    difference = abs(ab - ba)
    if difference <= beta
        return max(ab, ba) <= cstar ? 'I' : 'R'
    elseif min(ab, ba) > 0 && min(ab, ba) / difference >= gamma
        return 'R'
    end
    return ab > ba ? '>' : '<'
end


"""
    oreste(decisionMat, weights, fns; R, alpha, beta, gamma, cstar)

Apply ORESTE (Organisation, Rangement Et Synthèse De Données Relationnelles) method for a given matrix, weights, and 
criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights. ORESTE is an ordinal method, so only the order of the weights is used. 
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `R::Real`: Optional parameter of the generalized mean of the ranks in the projections. It is the arithmetic mean for 1 (default), 
   the harmonic mean for -1, the quadratic mean for 2, the minimum for -Inf, and the maximum for Inf. It can not be zero.
 - `alpha::Real`: Optional importance of the ranks of the criteria in the projections, between 0 and 1. The default is 0.5, that is, 
   the ranks of the criteria and the alternatives have the same importance.
 - `beta::Real`: Optional indifference threshold. It should be less than 1 / ((n - 1)m). 
 - `gamma::Real`: Optional incomparability threshold. It should be greater than (m - 2) / 4.
 - `cstar::Real`: Optional threshold (C*) that separates the indifference and the incomparability. It should be 
   less than 1 / (2(n - 1)).

The defaults of the thresholds are just inside of these limits.

# Description 
oreste() applies the ORESTE method to rank n alternatives subject to m criteria. In the first phase, the ranks of the criteria and 
the ranks of the alternatives for each criterion are combined, the results are ranked together, and the scores are the sums of these 
global ranks. The alternative with the lowest score is the best one. 

In the second phase, the preference intensities of the pairs are used to find the relations of the alternatives. An element 
of `relations` is '>' if the alternative in the row is preferred to the alternative in the column, '<' if it is the opposite, 
'I' if they are indifferent, and 'R' if they are incomparable. 

# Output 
- `::ORESTEResult`: ORESTEResult object that holds multiple outputs including scores, relations, and best index.

# Examples
```julia-repl
julia> decisionMat = [250.0 7 9; 200 8 5; 300 9 7; 275 6 8];

julia> weights = [0.5, 0.3, 0.2];

julia> fns = [minimum, maximum, maximum];

julia> result = oreste(decisionMat, weights, fns);

julia> result.scores
4-element Vector{Float64}:
 15.5
 18.0
 21.0
 23.5

julia> result.bestIndex
1
```

# References
Pastijn, Hugo, and Jan Leysen. "Constructing an outranking relation with ORESTE." Mathematical and Computer Modelling 
12.10-11 (1989): 1255-1268. https://doi.org/10.1016/0895-7177(89)90367-1

Adalı, Esra Aytaç, and Ayşegül Tuş Işık. "Ranking web design firms with the ORESTE method." Ege Academic Review 17.2 
(2017): 243-253.
"""
function oreste(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    R::Real = 1,
    alpha::Real = 0.5,
    beta::Union{Nothing,Real} = nothing,
    gamma::Union{Nothing,Real} = nothing,
    cstar::Union{Nothing,Real} = nothing,
)::ORESTEResult where {F<:Function}

    n, m = size(decisionMat)

    length(weights) == m || throw(ArgumentError("the length of the weights must be equal to the number of criteria"))
    length(fns) == m || throw(ArgumentError("the length of fns must be equal to the number of criteria"))
    all(f -> f == maximum || f == minimum, fns) || throw(ArgumentError("the functions must be either maximum or minimum"))
    iszero(R) && throw(ArgumentError("R can not be zero"))
    0 <= alpha <= 1 || throw(ArgumentError("alpha must be between 0 and 1"))

    # Phase 1: ranking of the alternatives
    criteriaRanks = bessonrank(-weights)

    alternativeRanks = zeros(Float64, n, m)
    for j = 1:m
        alternativeRanks[:, j] = bessonrank(fns[j] == maximum ? -decisionMat[:, j] : decisionMat[:, j])
    end

    projections = [projection(criteriaRanks[j], alternativeRanks[i, j], R, alpha) for i = 1:n, j = 1:m]

    globalRanks = reshape(bessonrank(vec(projections)), n, m)

    scores = vec(sum(globalRanks, dims = 2))

    # Phase 2: relations of the alternatives
    intensities = zeros(Float64, n, n)
    for a = 1:n, b = 1:n
        a == b && continue
        intensities[a, b] = sum(max.(globalRanks[b, :] .- globalRanks[a, :], 0)) / ((n - 1) * m^2)
    end

    # The limits are not included in the defaults
    tol = 1e-9
    thresholdbeta = beta === nothing ? (1 - tol) / ((n - 1) * m) : beta
    thresholdgamma = gamma === nothing ? (1 + tol) * max(m - 2, 0) / 4 : gamma
    thresholdcstar = cstar === nothing ? (1 - tol) / (2 * (n - 1)) : cstar

    relations = [
        a == b ? 'I' :
        relation(intensities[a, b], intensities[b, a], thresholdbeta, thresholdgamma, thresholdcstar) for a = 1:n, b = 1:n
    ]

    ranking = sortperm(scores)

    return ORESTEResult(
        decisionMat,
        weights,
        criteriaRanks,
        alternativeRanks,
        projections,
        globalRanks,
        intensities,
        relations,
        scores,
        ranking,
        first(ranking),
    )
end


"""
    oreste(setting; R, alpha, beta, gamma, cstar)

Apply ORESTE method for a given matrix, weights, and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - The optional arguments are the same as in `oreste(decisionMat, weights, fns)`.

# Output 
- `::ORESTEResult`: ORESTEResult object that holds multiple outputs including scores, relations, and best index.
"""
function oreste(
    setting::MCDMSetting;
    R::Real = 1,
    alpha::Real = 0.5,
    beta::Union{Nothing,Real} = nothing,
    gamma::Union{Nothing,Real} = nothing,
    cstar::Union{Nothing,Real} = nothing,
)::ORESTEResult
    oreste(setting.df, setting.weights, setting.fns, R = R, alpha = alpha, beta = beta, gamma = gamma, cstar = cstar)
end


function mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::ORESTEMethod) where {F<:Function}
    oreste(df, w, fns, R = method.R, alpha = method.alpha, beta = method.beta, gamma = method.gamma, cstar = method.cstar)
end

lowerisbetter(::ORESTEMethod) = true

end # end of module ORESTE
