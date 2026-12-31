module Normalizations 

import ..Utilities: normalize, colmins, colmaxs, floatifinteger

"""
    nullnormalization(data::Matrix, fns)::Matrix

Default normalization method for disabling normalization
"""
function nullnormalization(data::Matrix, fns)::Matrix 
    return data
end


"""
    vectornormnormalization(data::Matrix, fns)::Matrix

Default normalization method for Topsis, Moora, Moosra, Probid, and sProbid
"""
function vectornormnormalization(data::Matrix, fns)::Matrix
    return normalize(floatifinteger(data))
end



"""
    complementvectornormnormalization(data::Matrix, fns)::Matrix

Vector norm normalization that considers the directions of the criteria. The values are x / norm(x) for the 
maximized and 1 - x / norm(x) for the minimized criteria.

Default normalization method for Crisus.
"""
function complementvectornormnormalization(data::Matrix, fns)::Matrix
    A = vectornormnormalization(data, fns)
    for j = 1:size(A, 2)
        if fns[j] == minimum
            A[:, j] = 1 .- A[:, j]
        end
    end
    return A
end


"""
    logarithmicnormalization(data::Matrix, fns)::Matrix

The values are |p| for the maximized and |(1 - p) / (n - 1)| for the minimized criteria, where p = log(x) / sum(log.(x)) 
and n is the number of alternatives. An `ArgumentError` is thrown if the matrix has values that are not positive or the 
product of the values of a criterion is one, since the sum of the logarithms is zero.

Default normalization method for Logsta.
"""
function logarithmicnormalization(data::Matrix, fns)::Matrix
    all(>(0), data) || throw(ArgumentError("the values of the decision matrix must be positive"))
    A = log.(data)
    n = size(A, 1)
    for j = 1:size(A, 2)
        total = sum(A[:, j])
        # The sum can be slightly different from zero because of the rounding errors
        abs(total) <= 1e-12 * sum(abs, A[:, j]) &&
            throw(ArgumentError("the product of the values of the criterion $j must not be one"))
        A[:, j] = A[:, j] ./ total
        if fns[j] == minimum
            A[:, j] = (1 .- A[:, j]) ./ (n - 1)
        end
        A[:, j] = abs.(A[:, j])
    end
    return A
end


"""
    dividebycolumnsumnormalization(data::Matrix, fns)::Matrix

Default normalization method for Aras, Copras, Wenslo, Maxc, Centroidous, and Angular
"""
function dividebycolumnsumnormalization(data::Matrix, fns)::Matrix 
    data = floatifinteger(data)
    normalizedMat = similar(data)

    nrows, ncols = size(data)

    for col = 1:ncols
        columnsum = sum(data[:, col])
        for row = 1:nrows
            normalizedMat[row, col] = data[row, col] ./ columnsum
        end
    end

    return normalizedMat
end



"""
    maxminrangenormalization(data::Matrix, fns)::Matrix

Default normalization method for Cocoso, Critic, Ccsd, Dcritic, Sciv, Grey, Mabac, and Mairca
"""
function maxminrangenormalization(data::Matrix, fns)::Matrix 
    data = floatifinteger(data)
    A = similar(data)

    row, col = size(data)
    colMax = colmaxs(data)
    colMin = colmins(data)

    for i = 1:row
        for j = 1:col
            if fns[j] == maximum
                @inbounds A[i, j] =
                    (data[i, j] - colMin[j]) / (colMax[j] - colMin[j])
            elseif fns[j] == minimum
                @inbounds A[i, j] =
                    (colMax[j] - data[i, j]) / (colMax[j] - colMin[j])
            end
        end
    end

    return A
end 


"""
    inversemaxminrangenormalization(data::Matrix, fns)::Matrix

"""
function inversemaxminrangenormalization(data::Matrix, fns)::Matrix 
    data = floatifinteger(data)
    A = similar(data)

    row, col = size(data)
    colMax = colmaxs(data)
    colMin = colmins(data)

    for i = 1:row
        for j = 1:col
            if fns[j] == minimum
                @inbounds A[i, j] =
                    (data[i, j] - colMin[j]) / (colMax[j] - colMin[j])
            elseif fns[j] == maximum
                @inbounds A[i, j] =
                    (colMax[j] - data[i, j]) / (colMax[j] - colMin[j])
            end
        end
    end

    return A
end 

"""
    dividebycolumnmaxminnormalization(mat::Matrix, fns)

Default normalization method for Codas, Psi, Raps, Mcrat, Rawec, Rams, Ratmi, Wedba, Mara, Mpsi, and Lodeci.
The values are x / max(x) for the maximized and min(x) / x for the minimized criteria, so an `ArgumentError` 
is thrown if a minimized criterion has zero values or the maximum of a maximized criterion is zero.
"""
function dividebycolumnmaxminnormalization(mat::Matrix, fns)
    mat = floatifinteger(mat)
    
    nrows, ncols = size(mat)
    
    colMax = colmaxs(mat)
    colMin = colmins(mat)

    A = similar(mat)

    for i = 1:ncols
        if fns[i] == maximum
            iszero(colMax[i]) && throw(ArgumentError("criterion $i is maximized and its maximum must not be zero"))
            @inbounds A[:, i] = mat[:, i] ./ colMax[i]
        elseif fns[i] == minimum
            any(iszero, mat[:, i]) && throw(ArgumentError("criterion $i is minimized and must not have zero values"))
            @inbounds A[:, i] = colMin[i] ./ mat[:, i]
        end
    end

    return A 
end 


"""
    dividebycolumnmaxnormalization(mat::Matrix, fns)

Divides each column by its maximum regardless of the direction of the criterion. 
Default normalization method for Wisp and Cobra.
"""
function dividebycolumnmaxnormalization(mat::Matrix, fns)
    return mat ./ colmaxs(mat)'
end 


"""
    reversedividebycolumnmaxnormalization(mat::Matrix, fns)

Divides the values by the maximums of the columns, `x / max`, for the maximized criteria. The scale is reversed for the 
minimized criteria, as `1 - (x - min) / max`, so the best value is always 1.

Default normalization method for CRITIC-M and IQRBOW.
"""
function reversedividebycolumnmaxnormalization(mat::Matrix, fns)::Matrix
    mat = floatifinteger(mat)
    result = similar(mat)
    for j = 1:size(mat, 2)
        column = mat[:, j]
        if fns[j] == maximum
            result[:, j] = column ./ maximum(column)
        elseif fns[j] == minimum
            result[:, j] = 1 .- (column .- minimum(column)) ./ maximum(column)
        else
            throw(ArgumentError("the function of the criterion $j must be either maximum or minimum"))
        end
    end
    return result
end


"""
    targetrangenormalization(mat::Matrix, fns)

Normalizes the values by their distances to the ideal values `fns[j](mat[:, j])` relative to the ranges 
of the columns, as `0.01 + 0.99 * (1 - |x - ideal| / range)`. The ideal value can be the maximum, the minimum,
or a target value. A target outside of the range of its column can result in negative values. The values of 
a constant column are 1.

Default normalization method for Syai.
"""
function targetrangenormalization(mat::Matrix, fns)
    A = similar(mat, float(eltype(mat)))

    for (j, column) in enumerate(eachcol(mat))
        low, high = extrema(column)
        if high == low
            A[:, j] .= 1
        else
            ideal = fns[j](column)
            A[:, j] .= 0.01 .+ 0.99 .* (1 .- abs.(column .- ideal) ./ (high - low))
        end
    end

    return A
end


"""
    groupeddividebymaxminnormalization(mat::Matrix, fns)

    Default normalization method for seca.
"""
function groupeddividebymaxminnormalization(mat::Matrix, fns)
    mat = floatifinteger(mat)
    Amat = similar(mat)

    max_idx, min_idx = fns .== maximum, fns .== minimum
    
    # Normalize the decision matrix based on the concept of BC and NC

    if !all(iszero, max_idx)
        Amat[:, max_idx] .= mat[:, max_idx] ./ maximum(mat[:, max_idx])
    end

    if !all(iszero, min_idx)
        Amat[:, min_idx] .= minimum(mat[:, min_idx]) ./ mat[:, min_idx]
    end

    return Amat
end 


"""
    inversedividebycolumnmaxminnormalization(mat::Matrix, fns)

Default normalization method by Merec, and the second normalization of Rawec. The values are min(x) / x 
for the maximized and x / max(x) for the minimized criteria, so an `ArgumentError` is thrown if a maximized 
criterion has zero values or the maximum of a minimized criterion is zero.
"""
function inversedividebycolumnmaxminnormalization(mat::Matrix, fns)
    mat = floatifinteger(mat)
    NormalizeMatrix = similar(mat)
    row, col = size(mat)
    for j = 1:col
        if fns[j] == maximum
            any(iszero, mat[:, j]) && throw(ArgumentError("criterion $j is maximized and must not have zero values"))
        elseif fns[j] == minimum
            iszero(maximum(mat[:, j])) && throw(ArgumentError("criterion $j is minimized and its maximum must not be zero"))
        end
    end
    @inbounds for i = 1:row
        for j = 1:col
            if fns[j] == maximum
                NormalizeMatrix[i, j] = minimum(mat[:, j]) / mat[i, j]
            elseif fns[j] == minimum
                NormalizeMatrix[i, j] = mat[i, j] / maximum(mat[:, j])
            end
        end
    end
    return NormalizeMatrix
end 



"""
    dividebyallnormnormalization(mat::Matrix, fns)

Divides all values by the Euclidean norm of the whole matrix.
"""
function dividebyallnormnormalization(mat::Matrix, fns)
    return mat ./ sqrt(sum(mat .* mat))
end 


"""
    marcosnormalization(decisionMat::Matrix, fns)

Default normalization method for Marcos
"""
function marcosnormalization(decisionMat::Matrix, fns)

    decisionMat = floatifinteger(decisionMat)
    row, col = size(decisionMat)

    zerotype = eltype(decisionMat[1, :])

    AAI = zeros(zerotype, col)

    AI = zeros(zerotype, col)

    temp = [decisionMat; AI'; AAI']

    normalizedDecisionMat = similar(temp)

    @inbounds for i = 1:col
        if fns[i] == maximum
            AI[i] = maximum(decisionMat[:, i])
            temp[row+1, i] = AI[i]
            AAI[i] = minimum(decisionMat[:, i])
            temp[row+2, i] = AAI[i]
            normalizedDecisionMat[:, i] = temp[:, i] ./ AI[i]
        elseif fns[i] == minimum
            AI[i] = minimum(decisionMat[:, i])
            temp[row+1, i] = AI[i]
            AAI[i] = maximum(decisionMat[:, i])
            temp[row+2, i] = AAI[i]
            normalizedDecisionMat[:, i] = AI[i] ./ temp[:, i]
        end
    end

    return normalizedDecisionMat
end 

end #end of module Normalizations 