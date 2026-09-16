# geometry


function offset_matrices(S::SeisArray2D)
    offset_matrices(S.xcoord, S.ycoord)
end


function offset_matrices(S::SeisArray3D)
    offset_matrices(S.xcoord, S.ycoord, S.zcoord)
end


function offset_matrices(x_coords::AbstractVector{T}, y_coords::AbstractVector{T}) where {T<:AbstractFloat}

    N     = length(x_coords)
    mdx   = zeros(T, N, N)
    mdy   = zeros(T, N, N)
    mdist = zeros(T, N, N)

    @inbounds for i in 1:N, j in i+1:N
        dx = x_coords[j] - x_coords[i]
        dy = y_coords[j] - y_coords[i]
        d  = sqrt(dx*dx + dy*dy)
        mdx[i,j]   =  dx
        mdx[j,i]   = -dx
        mdy[i,j]   =  dy
        mdy[j,i]   = -dy
        mdist[i,j] =   d
        mdist[j,i] =   d
    end

    return mdx, mdy, mdist
end


function offset_matrices(x_coords::AbstractVector{T}, y_coords::AbstractVector{T}, z_coords::AbstractVector{T}) where {T<:AbstractFloat}

    N     = length(x_coords)
    mdx   = zeros(T, N, N)
    mdy   = zeros(T, N, N)
    mdz   = zeros(T, N, N)
    mdist = zeros(T, N, N)

    @inbounds for i in 1:N, j in i+1:N
        dx = x_coords[j] - x_coords[i]
        dy = y_coords[j] - y_coords[i]
        dz = z_coords[j] - z_coords[i]
        d  = sqrt(dx*dx + dy*dy + dz*dz)
        mdx[i,j]   =  dx
        mdx[j,i]   = -dx
        mdy[i,j]   =  dy
        mdy[j,i]   = -dy
        mdz[i,j]   =  dz
        mdz[j,i]   = -dz
        mdist[i,j] =   d
        mdist[j,i] =   d
    end

    return mdx, mdy, mdz, mdist
end