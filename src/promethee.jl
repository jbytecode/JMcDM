module PROMETHEE

export promethee, PrometheeMethod, PrometheeResult
export prometLevel, prometLinear, prometQuasi, prometUShape
export prometVShape

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
using ..Utilities



struct PrometheeMethod <: MCDMMethod
    pref::Array{Function,1}
    qs::Array{Union{Nothing,Float64},1}
    ps::Array{Union{Nothing,Float64},1}
end

struct PrometheeResult <: MCDMResult
    decisionMatrix::Matrix
    weights::Array{Float64,1}
    scores::Array{Float64,1}
    ranking::Array{Int64,1}
    bestIndex::Int64
    positiveFlows::Array{Float64,1}
    negativeFlows::Array{Float64,1}
    relations::Array{Symbol,2}
end



"""
    Linear preference function for PROMETHEE.

"""
function prometLinear(d::Number, q::Number, p::Number)::Float64
    if (d <= q)
        0
    elseif (q < d <= p)
        (d - q) / (p - q)
    else
        1
    end
end

"""
    V-shaped preference function for PROMETHEE.
        
"""
function prometVShape(d::Number, q::Any, p::Number)::Float64
    if (d <= 0)
        0
    elseif (0 < d <= p)
        d / p
    else
        1
    end
end

"""
    U-Shaped preference function for PROMETHEE.
        
"""
function prometUShape(d::Number, q::Any, p::Any)::Float64
    if (d <= 0)
        0
    else
        1
    end
end

"""
    Quasi preference function for PROMETHEE.
        
"""
function prometQuasi(d::Number, q::Number, p::Any)::Float64
    if (d <= q)
        0
    else
        1
    end
end

"""
    Level preference function for PROMETHEE.
        
"""
function prometLevel(d::Number, q::Number, p::Number)::Float64
    if (d <= q)
        0
    elseif (0 < d <= p)
        1 / 2
    else
        1
    end
end

"""
    preferencedegrees(decisionMatrix, weights, fns, prefs, qs, ps)

Return the matrix of the preference degrees. The element in the row i and the column j is the weighted sum of the 
preferences of the alternative i over the alternative j.
"""
function preferencedegrees(decisionMatrix::Matrix, weights::Vector, fns::Vector, prefs::Vector, qs::Vector, ps::Vector)::Matrix{Float64}
    actionCount, criteriaCount = size(decisionMatrix)

    degrees = zeros(Float64, actionCount, actionCount)

    for c = 1:criteriaCount
        direction = fns[c]([-1, 1])
        for i = 1:actionCount, j = 1:actionCount
            d = direction * (decisionMatrix[i, c] - decisionMatrix[j, c])
            degrees[i, j] += weights[c] * prefs[c](d, qs[c], ps[c])
        end
    end

    return degrees
end

"""
    flows(degrees)

Return the positive (leaving) and the negative (entering) flows for a matrix of preference degrees.
"""
function flows(degrees::Matrix{Float64})
    n = size(degrees, 1)
    positive = [sum(degrees[i, j] for j = 1:n if j != i) / (n - 1) for i = 1:n]
    negative = [sum(degrees[j, i] for j = 1:n if j != i) / (n - 1) for i = 1:n]
    return positive, negative
end

"""
    partialrelations(positive, negative)

Return the relations of the alternatives in the partial ranking of PROMETHEE I for the given positive and negative flows.
"""
function partialrelations(positive::Vector{Float64}, negative::Vector{Float64})::Matrix{Symbol}
    # The tolerance is for the rounding errors in the flows
    compare(x, y) = abs(x - y) < 1e-10 ? 0 : (x > y ? 1 : -1)

    n = length(positive)

    return map(Iterators.product(1:n, 1:n)) do (i, j)
        # Higher positive and lower negative flows are better
        comparisons = (compare(positive[i], positive[j]), compare(negative[j], negative[i]))
        if all(==(0), comparisons)
            :I
        elseif all(>=(0), comparisons)
            :P
        elseif all(<=(0), comparisons)
            :N
        else
            :R
        end
    end
end

"""
        promethee(decisionMatrix, weights, fns, prefs, qs, ps)

Apply PROMETHEE (Preference Ranking Organization METHod for Enrichment of Evaluations) method for a given matrix and weights.

# Arguments:
 - `decisionMatrix::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `prefs::Array{Function, 1}`: m-vector of preference functions that are prometLinear, prometVShape, prometUShape, prometQuasi, or prometLevel.
 - `qs::Array{Float64, 1}`: m-vector of q parameters that is used in corresponding preference function.
 - `ps::Array{Float64, 1}`: m-vector of p parameters that is used in corresponding preference function
 
# Description 
promethee() applies the PROMETHEE method to rank n strategies subject to m criteria which are supposed to be either maximized or minimized.

The complete ranking of PROMETHEE II is based on the net flows, which are given in `scores`. The partial ranking of PROMETHEE I 
is the intersection of the rankings by the positive and the negative flows and is given in `relations`. `relations[i, j]` is

 - `:P` if the alternative i is preferred to the alternative j, 
 - `:N` if the alternative j is preferred to the alternative i,
 - `:I` if they are indifferent, i.e., both flows are equal, 
 - `:R` if they are incomparable, i.e., one of them has a better positive flow and the other has a better negative flow.

# Output 
- `::PrometheeResult`: PrometheeResult object that holds multiple outputs including scores, best index, positive flows, negative 
  flows, and relations. `ranking` is in the order of the increasing scores, so its last element is the best alternative.

# Examples
```julia-repl
julia> decmat = [42.0 35 43 51; 
                     89 72 92 85;
                     14 85 17 40;
                     57 60 45 80;
                     48 32 43 40;
                     71 45 60 85;
                     69 40 72 55;
                     64 35 70 60];



julia> qs = [49, nothing, 45, 30];

julia> ps = [100, 98, 95, 80];

julia> weights = [0.25, 0.35, 0.22, 0.18];

julia> fns = [maximum, maximum, maximum, maximum];

julia> prefs = [prometLinear, prometVShape, prometLinear, prometLinear];

julia> result = promethee(decmat, weights, fns, prefs, qs, ps);

julia> result.scores
8-element Array{Float64,1}:
 -0.0698938775510204
  0.148590956382553
  0.061361984793917565
  0.04780408163265306
 -0.09859591836734694
  0.0006389755902360891
 -0.03236974789915966
 -0.057536454581832736

julia> result.bestIndex
2

julia> result.relations[1, 5]
:P
```

# References
İşletmeciler, Mühendisler ve Yöneticiler için Operasyonel, Yönetsel ve Stratejik Problemlerin
Çözümünde Çok Kriterli Karar verme Yöntemleri, Editörler: Bahadır Fatih Yıldırım ve Emrah Önder,
Dora, 2. Basım, 2015, ISBN: 978-605-9929-44-8

Brans, J. P., Ph. Vincke, and B. Mareschal. "How to select and how to rank projects: The PROMETHEE method." 
European Journal of Operational Research 24.2 (1986): 228-238. https://doi.org/10.1016/0377-2217(86)90044-5
"""
function promethee(
    decisionMatrix::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1},
    prefs::Array{P,1},
    qs::Array,
    ps::Array,
)::PrometheeResult where {F,P<:Function}

    w = Utilities.unitize(weights)

    positive, negative = flows(preferencedegrees(decisionMatrix, w, fns, prefs, qs, ps))

    # Net flow: leaving flow (positive) minus entering flow (negative), larger is better
    scores = positive - negative

    rankings = scores |> sortperm

    bestIndex = rankings |> last

    return PrometheeResult(
        decisionMatrix,
        w,
        scores,
        rankings,
        bestIndex,
        positive,
        negative,
        partialrelations(positive, negative),
    )

end



"""
        promethee(setting, prefs, qs, ps)

Apply PROMETHEE (Preference Ranking Organization METHod for Enrichment of Evaluations) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `prefs::Array{Function, 1}`: m-vector of preference functions that are prometLinear, prometVShape, prometUShape, prometQuasi, or prometLevel.
 - `qs::Array{Float64, 1}`: m-vector of q parameters that is used in corresponding preference function.
 - `ps::Array{Float64, 1}`: m-vector of p parameters that is used in corresponding preference function
 
# Description 
promethee() applies the PROMETHEE method to rank n strategies subject to m criteria which are supposed to be either maximized or minimized.

The complete ranking of PROMETHEE II is based on the net flows, which are given in `scores`. The partial ranking of PROMETHEE I 
is the intersection of the rankings by the positive and the negative flows and is given in `relations`. `relations[i, j]` is

 - `:P` if the alternative i is preferred to the alternative j, 
 - `:N` if the alternative j is preferred to the alternative i,
 - `:I` if they are indifferent, i.e., both flows are equal, 
 - `:R` if they are incomparable, i.e., one of them has a better positive flow and the other has a better negative flow.

# Output 
- `::PrometheeResult`: PrometheeResult object that holds multiple outputs including scores, best index, positive flows, negative 
  flows, and relations. `ranking` is in the order of the increasing scores, so its last element is the best alternative.

"""
function promethee(
    setting::MCDMSetting,
    prefs::Array{F,1},
    qs::Array,
    ps::Array,
)::PrometheeResult where {F<:Function}
    promethee(setting.df, setting.weights, setting.fns, prefs, qs, ps)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::PrometheeMethod) where {F<:Function} =
    promethee(df, w, fns, method.pref, method.qs, method.ps)

end # end of module PROMETHEE
