
module SeisArrayBase
    
    import Base: filter!
    using Statistics
    using Interpolations
    using Contour

    include("types.jl")
    export SeisArray2D, SeisArray3D

    include("utils.jl")
    export windowing, window_start, circdiff

    include("array_geometry.jl")
    export offset_matrices, array_aperture, array_rmax

    include("filter.jl")
    export filter!

    include("grid.jl")
    export slowness_grids, interpolate_grids!, get_slowness_coord, get_delays

    include("polygon_geometry.jl")
    include("uncertainty.jl")
    export uncertainty_contour

end # module SeisArrayBase
