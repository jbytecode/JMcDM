module Copeland

export copeland


import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..Topsis: TopsisMethod, TopsisResult, topsis
import ..ARAS: ArasMethod, ARASResult, aras
import ..COCOSO: CocosoMethod, cocoso
import ..CODAS: CodasMethod, codas
import ..COPRAS: CoprasMethod, copras
import ..EDAS: EdasMethod, edas
import ..MABAC: MabacMethod, mabac
import ..MAIRCA: MaircaMethod, mairca
import ..MARCOS: MarcosMethod, marcos
import ..MOORA: MooraMethod, moora
import ..MOOSRA: MoosraMethod, moosra
import ..PIV: PIVMethod, piv
import ..PSI: PSIMethod, psi
import ..ROV: ROVMethod, rov
import ..SAW: SawMethod, saw
import ..VIKOR: VikorMethod, vikor
import ..WASPAS: WaspasMethod, waspas
import ..WPM: WPMMethod, wpm
import ..RAM: RAMMethod, ram
import ..WISP: WISPMethod, wisp
import ..RAPS: RAPSMethod, raps
import ..MCRAT: MCRATMethod, mcrat
import ..COBRA: COBRAMethod, cobra
import ..RAWEC: RAWECMethod, rawec
import ..RAMS: RAMSMethod, rams
import ..RATMI: RATMIMethod, ratmi
import ..SYAI: SYAIMethod, syai
import ..PROBID: PROBIDMethod, probid
import ..SPROBID: SPROBIDMethod, sprobid
import ..WEDBA: WEDBAMethod, wedba
import ..MULTIMOORA: MULTIMOORAMethod, multimoora




function level_of_dominance(v1::Array{Int,1}, v2::Array{Int,1})::Int64
    lod = zero(Int64)
    n = length(v1)
    for i = 1:n
        if v1[i] < v2[i]
            lod += 1
        end
    end
    return lod
end

function dominance_scores(ordering_mat::Array{Int,2})::Array{Int,2}
    n, _ = size(ordering_mat)
    lev_dom = zeros(Int64, n, n)
    for i = 1:n
        for j = 1:n
            lev_dom[i, j] = level_of_dominance(ordering_mat[i, :], ordering_mat[j, :])
        end
    end
    return lev_dom
end

function winloss_scores(dommat::Array{Int,2})::Array{Int,2}
    n, _ = size(dommat)
    winlossmat = zeros(Int64, n, n)
    for i = 1:n
        for j = 1:n
            winlossmat[i, j] = Int(sign(dommat[i, j] - dommat[j, i]))
        end
    end
    return winlossmat
end



"""
        copeland(ordering_mat)

# Arguments
 - `ordering_mat`::Array{Int, 2}`: Matrix of ranks, one column per method; rank 1 is the best.

# Description 
The function takes a matrix of ranks as input. Each column holds the ranks of the alternatives
under one method, with rank 1 for the best alternative. For every pair of alternatives, the
methods that rank one above the other are counted, and the function returns the Copeland score
of each alternative (number of pairwise wins minus number of pairwise losses). The alternative 
with the highest score is the winner. 

# Output 
- `::Array{Int, 1}`: Vector of Copeland scores.
"""
function copeland(ordering_mat::Array{Int,2})::Array{Int,1}
    winlosses = ordering_mat |> dominance_scores |> winloss_scores
    n, _ = size(winlosses)
    scores = map(i -> Int(sum(winlosses[i, :])), 1:n)
    return scores
end

"""
# Example 

```julia-repl
julia> using JMcDM

julia> df = DataFrame(
    :c1 => [1.0, 2, 3, 4],
    :c2 => [5.0, 6, 7, 8],
    :c3 => [10.0, 11, 12, 13],
    :c4 => [20.0, 30, 40, 360],
)

julia> weights = [0.25, 0.25, 0.25, 0.25]
julia> fns = [maximum, maximum, maximum, maximum]

julia> met = [
    PIVMethod(),
    PSIMethod(),
    ROVMethod(),
    SawMethod(),
    VikorMethod(),
    WaspasMethod(),
    WPMMethod(),
]

julia> result = copeland(Matrix(df), weights, fns, met);

julia> result["Saw"]
4-element Vector{Int64}:
 4
 3
 2
 1

julia> result["Copeland"]
4-element Vector{Int64}:
 -3
 -1
  1
  3
```

The result holds the ranks given by each method (rank 1 is the best) and the Copeland scores;
the fourth alternative, which has the largest value on every criterion, gets the highest score.

"""
function copeland(
    df::Matrix,
    w::Vector,
    fns::Vector,
    methods::Vector{T},
) where {T<:MCDMMethod}
    nmethods = length(methods)
    ncases, _ = size(df)
    scoresmat = zeros(Int64, (ncases, nmethods))
    dictt = Dict()

    for i = 1:nmethods
        if methods[i] isa TopsisMethod
            dictt["Topsis"] = topsis(df, w, fns).scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa ArasMethod
            dictt["Aras"] = aras(df, w, fns).scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa CocosoMethod
            dictt["Cocoso"] = cocoso(df, w, fns).scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa CodasMethod
            dictt["Codas"] = codas(df, w, fns).scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa CoprasMethod
            dictt["Copras"] = copras(df, w, fns).scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa EdasMethod
            dictt["Edas"] = edas(df, w, fns).scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa MabacMethod
            dictt["Mabac"] = mabac(df, w, fns).scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa MaircaMethod
            dictt["Mairca"] = mairca(df, w, fns).scores |> x -> sortperm(x) |> invperm
        elseif methods[i] isa MarcosMethod
            dictt["Marcos"] = marcos(df, w, fns).scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa MooraMethod
            result = moora(df, w, fns, method = methods[i].method, normalization = methods[i].normalization)
            # Larger is better for the ratio scores, smaller for the reference scores
            dictt["Moora"] = sortperm(result.scores, rev = result.mooraType == :ratio) |> invperm
        elseif methods[i] isa MoosraMethod
            dictt["Moosra"] = moosra(df, w, fns).scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa PIVMethod
            dictt["Piv"] = piv(df, w, fns).scores |> x -> sortperm(x) |> invperm
        elseif methods[i] isa PSIMethod
            dictt["Psi"] = psi(df, fns).scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa ROVMethod
            dictt["Rov"] = rov(df, w, fns).scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa SawMethod
            dictt["Saw"] = saw(df, w, fns).scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa VikorMethod
            dictt["Vikor"] = vikor(df, w, fns).scores |> x -> sortperm(x) |> invperm
        elseif methods[i] isa WaspasMethod
            dictt["Waspas"] = waspas(df, w, fns).scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa WPMMethod
            dictt["Wpm"] = wpm(df, w, fns).scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa RAMMethod
            dictt["Ram"] = ram(df, w, fns).scores |> x -> sortperm(x, rev = true) |> invperm 
        elseif methods[i] isa WISPMethod
            result = wisp(df, w, fns, normalization = methods[i].normalization)
            dictt["Wisp"] = result.scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa RAPSMethod
            result = raps(df, w, fns, normalization = methods[i].normalization)
            dictt["Raps"] = result.scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa MCRATMethod
            result = mcrat(df, w, fns, normalization = methods[i].normalization)
            dictt["Mcrat"] = result.scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa COBRAMethod
            result = cobra(df, w, fns, normalization = methods[i].normalization)
            dictt["Cobra"] = result.scores |> x -> sortperm(x) |> invperm
        elseif methods[i] isa RAWECMethod
            result = rawec(df, w, fns, normalization = methods[i].normalization, inversenormalization = methods[i].inversenormalization)
            dictt["Rawec"] = result.scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa RAMSMethod
            result = rams(df, w, fns, normalization = methods[i].normalization)
            dictt["Rams"] = result.scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa RATMIMethod
            result = ratmi(df, w, fns, normalization = methods[i].normalization, v = methods[i].v)
            dictt["Ratmi"] = result.scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa SYAIMethod
            result = syai(df, w, fns, normalization = methods[i].normalization, beta = methods[i].beta)
            dictt["Syai"] = result.scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa PROBIDMethod
            result = probid(df, w, fns, normalization = methods[i].normalization)
            dictt["Probid"] = result.scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa SPROBIDMethod
            result = sprobid(df, w, fns, normalization = methods[i].normalization)
            dictt["Sprobid"] = result.scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa WEDBAMethod
            result = wedba(df, w, fns, normalization = methods[i].normalization)
            dictt["Wedba"] = result.scores |> x -> sortperm(x, rev = true) |> invperm
        elseif methods[i] isa MULTIMOORAMethod
            # The ranking of MULTIMOORA already holds the ranks of the alternatives
            dictt["Multimoora"] = multimoora(df, w, fns, normalization = methods[i].normalization).ranking
        else
            error("Method not implemented")
        end
    end

    i = 1
    names = []
    resultdict = dictt
    for (k, v) in dictt
        scoresmat[:, i] = v
        append!(names, k)
        i += 1
    end
    allresult = copeland(scoresmat)
    resultdict["Copeland"] = allresult

    return resultdict
end

end # end of module
