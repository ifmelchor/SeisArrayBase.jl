# grid_interpolation.jl
# functions: interpolate_grids, get_slowness_coord, get_delays

# número de pasos por lado (al menos 1); la tolerancia evita que 0.3/0.1 = 2.999… pierda un paso
_nsteps(smax::T, ds::T) where {T<:AbstractFloat} = max(1, floor(Int, smax / ds + sqrt(eps(T))))

# grilla simétrica de 2m+1 puntos en [-smax, smax]: incluye 0 y ±smax, paso efectivo smax/m ≥ ds
_sym_grid(smax::T, ds::T) where {T<:AbstractFloat} = (m = _nsteps(smax, ds); range(-smax, smax, length=2m+1))

"""
    slowness_grids(slowmax, slowint_c, slowfw, slowint_f) -> (s_grid_c, rfine, s_grid)

Grillas simétricas de `2m+1` puntos en `[-slowmax, slowmax]` (incluyen 0 y ±slowmax).
El paso efectivo es `slowmax/m ≥` el pedido, por lo que la grilla queda determinada
por `slowmax` y su longitud: `range(-slowmax, slowmax, length=n)`.
`rfine` (offsets del refinamiento) usa el mismo paso efectivo que `s_grid`.
"""
function slowness_grids(slowmax::T, slowint_c::T, slowfw::T, slowint_f::T) where {T<:AbstractFloat}
    s_grid_c = _sym_grid(slowmax, slowint_c)
    s_grid   = _sym_grid(slowmax, slowint_f)

    h     = step(s_grid)
    mf    = _nsteps(slowfw, h)
    rfine = range(-mf * h, mf * h, length=2mf+1)

    return s_grid_c, rfine, s_grid
end


function interpolate_grids!(buffer_grid::AbstractMatrix{T}, coarse_grid::AbstractMatrix{T}, fine_grid::AbstractMatrix{T}, buffer_range::AbstractVector{T}, coarse_range::AbstractVector{T}, fine_range_x::AbstractVector{T}, fine_range_y::AbstractVector{T}) where T<:Real

    N_buffer = size(buffer_grid, 1)

    # Interpolador Coarse
    itp_coarse = scale(interpolate(coarse_grid, BSpline(Linear())), coarse_range, coarse_range)
    etp_coarse = extrapolate(itp_coarse, Flat())

    @inbounds for j in 1:N_buffer
        sy = buffer_range[j]
        @simd for i in 1:N_buffer
            sx = buffer_range[i]
            buffer_grid[i, j] = etp_coarse(sx, sy)
        end
    end

    # Interpolador Fine
    itp_fine = scale(interpolate(fine_grid, BSpline(Linear())), fine_range_x, fine_range_y)
    etp_fine = extrapolate(itp_fine, Flat())

    # calcular índices del parche fino y los extremos
    buf_min  = first(buffer_range)
    inv_step = one(T) / step(buffer_range)
    fine_min_x, fine_max_x = first(fine_range_x), last(fine_range_x)
    fine_min_y, fine_max_y = first(fine_range_y), last(fine_range_y)

    # Eje X
    raw_start_x = (fine_min_x - buf_min) * inv_step + one(T)
    raw_end_x   = (fine_max_x - buf_min) * inv_step + one(T)
    
    idx_start_x = clamp(ceil(Int, raw_start_x), 1, N_buffer)
    idx_end_x   = clamp(floor(Int, raw_end_x),  1, N_buffer)
    
    # Eje Y
    raw_start_y = (fine_min_y - buf_min) * inv_step + one(T)
    raw_end_y   = (fine_max_y - buf_min) * inv_step + one(T)

    idx_start_y = clamp(ceil(Int, raw_start_y), 1, N_buffer)
    idx_end_y   = clamp(floor(Int, raw_end_y),  1, N_buffer)

    @inbounds for j in idx_start_y:idx_end_y
        sy = buffer_range[j]
        @simd for i in idx_start_x:idx_end_x
            sx = buffer_range[i]
            buffer_grid[i, j] = etp_fine(sx, sy)
        end
    end
end


function get_slowness_coord(slow::T, bazm::T, slow0::Vector{T}, slowmax::T, slowint::T) where T<:Real

    rad = deg2rad(bazm)
    px_theo = -slow * sin(rad)
    py_theo = -slow * cos(rad)

    r  = -slowmax:slowint:slowmax
    sx = collect(r .+ slow0[1])
    sy = collect(r .+ slow0[2])
    ii = argmin(abs.(sx .- px_theo))
    jj = argmin(abs.(sy .- py_theo))

    px = sx[ii]
    py = sy[jj]

    return px, py
end


function get_delays(slow::T, bazm::T, slow0::Vector{T}, slowmax::T, slowint::T, xcoord::Array{T}, ycoord::Array{T}) where T<:Real

    px, py  = get_slowness_coord(slow, bazm, slow0, slowmax, slowint)

    nsta = length(xcoord)
    xref = mean(xcoord)
    yref = mean(ycoord)
    dx = (xcoord .- xref)
    dy = (ycoord .- yref)

    # Calcular Delta Times en segundos
    dt = [(px * dx[i] + py * dy[i]) for i in 1:nsta]

    return dt, [px, py]
end

