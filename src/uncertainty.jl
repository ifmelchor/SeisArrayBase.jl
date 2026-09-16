# uncertainty.jl

function uncertainty_contour(sx, sy, zmap, level)

    # Calcular contornos
    c = contours(sx, sy, zmap, [level])

    if isempty(levels(c)) || isempty(lines(levels(c)[1]))
        return nothing
    end

    cl = lines(levels(c)[1])
    ncontour = length(cl)

    if ncontour == 0
        return nothing
    end
    
    ratio = NaN
    idx = 1

    if ncontour == 1
        Xs, Ys    = coordinates(cl[1])
    else
        # si hay mas de un contorno, 
        # toma por bueno el contorno dominante
        sizes = map(1:ncontour) do nc
            Xs, Ys = coordinates(cl[nc])
            contour_size(Xs, Ys)
        end

        sort_idx = sortperm(sizes, rev=true)
        max_s = sizes[sort_idx[1]] # dominante
        sec_s = sizes[sort_idx[2]] # secundario

        # calcula la relacion entre dominante y secundario
        ratio = sec_s / max_s
        idx = sort_idx[1]
    end

    # coordenadas del contorno dominante
    Xs, Ys = coordinates(cl[idx])
    is_closed = (Xs[1] ≈ Xs[end]) && (Ys[1] ≈ Ys[end])

    # calcula el centroide
    sx_mean, sy_mean = polygon_centroid(Xs, Ys)
    s_mean   = hypot(sx_mean, sy_mean)
    baz_mean = mod(atand(-sx_mean,-sy_mean), 360.0)

    # limites de lentitud
    slo_vec = hypot.(Xs, Ys)
    s_min, s_max = extrema(slo_vec)
    s_width = s_max-s_min

    # limites de back-azimuth
    ang = mod.(atand.(-Xs, -Ys), 360.0)
    sort!(ang)

    diffs = diff(ang)
    push!(diffs, 360.0 - (ang[end] - ang[1]))

    max_gap, idx_gap = findmax(diffs)
    baz_width = 360.0 - max_gap
    
    if max_gap > 180.0
        if idx_gap == length(diffs)
            baz_min = ang[1]
            baz_max = ang[end]
        else
            baz_min = ang[idx_gap + 1]
            baz_max = ang[idx_gap]
        end
    else
        baz_min, baz_max = minimum(ang), maximum(ang)
    end

    return (
        ratio = ratio,
        slowmin = s_min,
        slow = s_mean,
        slowmax = s_max,
        sloww = s_width,
        bazmin = baz_min,
        baz = baz_mean,
        bazmax = baz_max,
        bazw = baz_width,
    )
end

