# polygon_geometry.jl

function contour_size(x::AbstractVector{T}, y::AbstractVector{T}) where T<:Real

    area = zero(T)
    n = length(x)
    @inbounds for i in 1:n-1
        area += x[i] * y[i+1] - x[i+1] * y[i]
    end
    return abs(area + x[n]*y[1] - x[1]*y[n]) / T(2)
end


function polygon_centroid(x::AbstractVector{T}, y::AbstractVector{T}) where T<:Real
    
    n = length(x)
    if n < 3
        return sum(x)/n, sum(y)/n
    end

    A  = zero(T)
    Cx = zero(T)
    Cy = zero(T)

    # Shoelace
    @inbounds for i in 1:n
        j = (i == n) ? 1 : i + 1
        cross = x[i] * y[j] - x[j] * y[i]
        A  += cross
        Cx += (x[i] + x[j]) * cross
        Cy += (y[i] + y[j]) * cross
    end

    area = A * T(0.5)

    # área cercana a 0
    if abs(area) < sqrt(eps(T))
        return sum(x)/n, sum(y)/n
    end

    factor = T(1.0) / (T(6.0) * area)
    
    return Cx * factor, Cy * factor
end
