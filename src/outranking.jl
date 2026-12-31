# Functions shared by the ELECTRE methods
module Outranking

import ..Utilities

# The indices are sums of weights, so they are compared with the thresholds using a tolerance
const TOLERANCE = 1e-10

function checkfns(fns)
    all(f -> f == maximum || f == minimum, fns) ||
        throw(ArgumentError("The elements of fns must be either maximum or minimum"))
end

# The matrix in which the higher values are better for all of the criteria
function benefitmatrix(decisionMat::Matrix, fns)::Matrix
    checkfns(fns)
    signs = map(f -> f == maximum ? 1 : -1, fns)
    return Utilities.floatifinteger(decisionMat) .* signs'
end

# Total weight of the criteria for which i is at least as good as j
function concordance(benefits::Matrix, w::Vector)::Matrix
    n = size(benefits, 1)
    return [sum(w[benefits[i, :].>=benefits[j, :]]) for i = 1:n, j = 1:n]
end

# The largest scaled advantage of j over i
function discordance(benefits::Matrix, scales::Vector)::Matrix
    n = size(benefits, 1)
    return [max(maximum((benefits[j, :] .- benefits[i, :]) ./ scales), 0) for i = 1:n, j = 1:n]
end

# Ranges of the criteria. The scale of a constant criterion is 1, since all of its differences are zero
function criterionscales(benefits::Matrix, scales)::Vector{Float64}
    m = size(benefits, 2)
    if isnothing(scales)
        return map(1:m) do j
            lower, upper = extrema(benefits[:, j])
            lower == upper ? 1.0 : Float64(upper - lower)
        end
    end
    length(scales) == m || throw(ArgumentError("scales must have an element for each criterion"))
    all(scales .> 0) || throw(ArgumentError("scales must be positive"))
    return Float64.(scales)
end

# Is there a path from i to j?
function closure(graph::AbstractMatrix{Bool})::Matrix{Bool}
    reach = Matrix{Bool}(graph)
    n = size(reach, 1)
    for k = 1:n, i = 1:n, j = 1:n
        reach[i, j] |= reach[i, k] && reach[k, j]
    end
    return reach
end

# Group of each node, where the nodes on the same circuit are in the same group
function circuitgroups(graph::AbstractMatrix{Bool})::Vector{Vector{Int}}
    reach = closure(graph)
    n = size(reach, 1)
    return unique([[j for j = 1:n if i == j || (reach[i, j] && reach[j, i])] for i = 1:n])
end

# The nodes that are not outranked by the other nodes, where a circuit is considered as a single node
function undominated(graph::AbstractMatrix{Bool}, nodes::Vector{Int})::Vector{Int}
    reach = closure(graph[nodes, nodes])
    return [nodes[i] for i in eachindex(nodes) if all(j -> !reach[j, i] || reach[i, j], eachindex(nodes))]
end

# One plus the number of the alternatives in the previous classes
function classranks(classes::Vector{Vector{Int}})::Vector{Int}
    ranks = zeros(Int, sum(length, classes))
    position = 1
    for class in classes
        ranks[class] .= position
        position += length(class)
    end
    return ranks
end

# Intersection of two complete preorders. :P preferred, :N not preferred, :I indifferent, :R incomparable
function intersection(ranks1::Vector{Int}, ranks2::Vector{Int})::Matrix{Symbol}
    n = length(ranks1)
    return map(Iterators.product(1:n, 1:n)) do (i, j)
        d1 = sign(ranks1[j] - ranks1[i])
        d2 = sign(ranks2[j] - ranks2[i])
        d1 * d2 < 0 ? :R : d1 + d2 > 0 ? :P : d1 + d2 < 0 ? :N : :I
    end
end

# A threshold is either a constant or a function of the performance
threshold(t::Real, performance) = t
threshold(t::Function, performance) = t(performance)

# The concordance and the credibility of "a is at least as good as b" for pseudo-criteria. Higher values of a and b are better
function pairindices(a::Vector, b::Vector, w::Vector, qs::Vector, ps::Vector, vs::Vector)
    partial = zeros(length(w))
    discordance = zeros(length(w))
    for j in eachindex(w)
        q, p, v = qs[j], ps[j], vs[j]
        0 <= q <= p <= v || throw(ArgumentError("The thresholds must satisfy 0 <= q <= p <= v"))

        advantage = b[j] - a[j]
        partial[j] = advantage <= q ? 1 : advantage >= p ? 0 : (p - advantage) / (p - q)
        discordance[j] = advantage <= p ? 0 : advantage >= v ? 1 : isinf(v) ? 0 : (advantage - p) / (v - p)
    end
    # The sum of the weights can be slightly different from 1
    concordance = min(sum(w .* partial), 1.0)
    credibility = concordance * prod((1 - d) / (1 - concordance) for d in discordance if d > concordance; init = 1.0)
    return concordance, credibility
end

end # end of module Outranking
