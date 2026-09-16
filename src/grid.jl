# grid_interpolation.jl
# functions: interpolate_grids, get_slowness_coord, get_delays

function slowness_grids(slowmax::T, slowint_c::T, slowfw::T, slowint_f::T) where {T<:AbstractFloat}
    s_grid_c = -slowmax:slowint_c:slowmax
    rfine    = -slowfw:slowint_f:slowfw
    s_grid   = -slowmax:slowint_f:slowmax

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

