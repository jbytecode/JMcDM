module ELECTRE1

export electre1, Electre1Method, Electre1Result

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Outranking
import ..Utilities


struct Electre1Method <: MCDMMethod
    c::Float64
    d::Float64
    scales::Union{Nothing,Vector{Float64}}
end

Electre1Method(; c = 0.75, d = 0.5, scales = nothing) = Electre1Method(c, d, scales)

struct Electre1Result <: MCDMResult
    decisionMatrix::Matrix
    weights::Array{Float64,1}
    concordance::Matrix
    discordance::Matrix
    outranking::Matrix{Bool}
    circuits::Vector{Vector{Int64}}
    kernel::Vector{Int64}
    bestIndex::Tuple
end


# The kernel of the graph in which each circuit is reduced to a single node. It is unique
function findkernel(outranking::AbstractMatrix{Bool}, groups::Vector{Vector{Int}})::Vector{Int}
    kernel = Int[]
    remaining = groups
    while !isempty(remaining)
        outranks(g, h) = g != h && any(outranking[g, h])
        selected = filter(g -> !any(h -> outranks(h, g), remaining), remaining)
        append!(kernel, selected...)
        remaining = filter(g -> !(g in selected) && !any(h -> outranks(h, g), selected), remaining)
    end
    return sort(kernel)
end


"""
        electre1(decisionMat, weights, fns; c = 0.75, d = 0.5, scales)

Apply ELECTRE I (ELimination Et Choix Traduisant la REalité) method for a given matrix and weights. The method selects a 
subset of the alternatives and does not rank them. 

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `c::Real`: Optional concordance threshold between 0 and 1.
 - `d::Real`: Optional discordance threshold between 0 and 1.
 - `scales::Vector`: Optional m-vector of the lengths of the scales that divide the differences in the discordance index. The 
   default is the range of each criterion. If all of the criteria are measured on the same scale, the length of this scale can be 
   given for each of them, as in the original method.

# Description 
The concordance of (i, j) is the total weight of the criteria for which i is at least as good as j. The discordance is the largest 
scaled advantage of j over i. The alternative i outranks j if the concordance is at least `c` and the discordance is at most `d`. 

The selected alternatives are the kernel of the outranking graph: they do not outrank each other, and each of the other 
alternatives is outranked by at least one of them. The alternatives on a circuit of the graph are considered as equivalent, so they 
are either all selected or all eliminated. They are reported in `circuits`.

`electre` is a different version of the method, which uses the net concordance and discordance values instead of the thresholds.

# Output 
- `::Electre1Result`: Electre1Result object that holds multiple outputs including the outranking relation and the kernel. `bestIndex` 
  is the tuple of the alternatives in the kernel.

# Examples
```julia-repl
julia> decmat = [1 2 1 5 2 2 4; 3 5 3 5 3 3 3; 3 5 3 5 3 2 2; 1 2 2 5 1 1 1; 1 1 3 5 4 1 5];

julia> weights = [0.078, 0.118, 0.157, 0.314, 0.235, 0.039, 0.059];

julia> fns = fill(maximum, 7);

julia> result = electre1(decmat, weights, fns, scales = fill(4, 7));

julia> result.kernel
3-element Vector{Int64}:
 2
 3
 5

julia> result.circuits
1-element Vector{Vector{Int64}}:
 [2, 3]
```

# References
Roy, Bernard. "Classement et choix en présence de points de vue multiples." Revue française d'informatique et de recherche 
opérationnelle 2.8 (1968): 57-75. https://doi.org/10.1051/ro/196802V100571
"""
function electre1(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    c::Real = 0.75,
    d::Real = 0.5,
    scales::Union{Nothing,Vector{<:Real}} = nothing,
)::Electre1Result where {F<:Function}

    0 <= c <= 1 && 0 <= d <= 1 || throw(ArgumentError("The thresholds must be between 0 and 1"))

    benefits = Outranking.benefitmatrix(decisionMat, fns)
    w = Utilities.unitize(weights)

    concordance = Outranking.concordance(benefits, w)
    discordance = Outranking.discordance(benefits, Outranking.criterionscales(benefits, scales))

    tol = Outranking.TOLERANCE
    outranking = (concordance .>= c - tol) .& (discordance .<= d + tol)
    for i in axes(outranking, 1)
        outranking[i, i] = false
    end

    groups = Outranking.circuitgroups(outranking)
    kernel = findkernel(outranking, groups)

    return Electre1Result(
        decisionMat,
        w,
        concordance,
        discordance,
        outranking,
        filter(g -> length(g) > 1, groups),
        kernel,
        Tuple(kernel),
    )
end


"""
        electre1(setting; c = 0.75, d = 0.5, scales)

Apply ELECTRE I (ELimination Et Choix Traduisant la REalité) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `c::Real`: Optional concordance threshold between 0 and 1.
 - `d::Real`: Optional discordance threshold between 0 and 1.
 - `scales::Vector`: Optional m-vector of the lengths of the scales of the criteria.

# Output 
- `::Electre1Result`: Electre1Result object that holds multiple outputs including the outranking relation and the kernel.
"""
function electre1(setting::MCDMSetting; kwargs...)::Electre1Result
    electre1(setting.df, setting.weights, setting.fns; kwargs...)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::Electre1Method) where {F<:Function} =
    electre1(df, w, fns, c = method.c, d = method.d, scales = method.scales)

end # end of module ELECTRE1
