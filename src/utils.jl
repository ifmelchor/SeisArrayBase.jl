# utils

function windowing(npts::Int, lwin::Int, nadv::Real; toff_samp::Int=0)
    step = round(Int, lwin * nadv)
    nwin = div(npts - 2*toff_samp - lwin, step) + 1
    return step, nwin
end


@inline window_start(nk::Int, step::Int, toff_samp::Int=0) = 1 + toff_samp + step*(nk-1)


function circdiff(a::T, b::T) where {T<:AbstractFloat}
    d = abs(a - b) % T(360)
    return d > T(180) ? T(360) - d : d
end


function pearson_overlap(sref::AbstractVector{T}, smov::AbstractVector{T}, lag::Int, N::Int, min_overlap::Int=50) where {T<:Real}

    # Si lag > 0: s_mov se desplaza a la derecha (sus primeros datos salen, entran ceros imaginarios)
    
    if lag >= 0
        # s_ref: desde (1 + lag) hasta N
        # s_mov: desde 1 hasta (N - lag)
        range_ref = (1+lag):N
        range_mov = 1:(N-lag)
    else # lag < 0
        # s_mov se desplaza a la izquierda
        # s_ref: desde 1 hasta (N + lag)  (recuerda que lag es negativo)
        # s_mov: desde (1 - lag) hasta N
        range_ref = 1:(N+lag)
        range_mov = (1-lag):N
    end
    
    # Pocos samples = Correlación falsa
    len_overlap = length(range_ref)
    if len_overlap < min_overlap
        return zero(T)
    end

    # recorta la seccion
    v_ref = @view sref[range_ref]
    v_mov = @view smov[range_mov]
    
    # Calcular Pearson sobre las vistas
    num    = zero(T)
    sq_ref = zero(T)
    sq_mov = zero(T)
    
    @inbounds @simd for i in 1:len_overlap
        x = v_ref[i]
        y = v_mov[i]
        num    = muladd(x, y, num)
        sq_ref = muladd(x, x, sq_ref)
        sq_mov = muladd(y, y, sq_mov)
    end
    
    den = sqrt(sq_ref * sq_mov)
    
    if den > 1e-12
        return num / den
    else
        return zero(T)
    end
end


