"""
    random_point_in_sphere([rng], R::Real=1.0)

Generate a uniformly distributed random 3D point inside a solid sphere of radius `R`.
"""
function random_point_in_sphere(rng::AbstractRNG, R::T,
                                center::NTuple{3,T}=(zero(T),zero(T),zero(T))) where {T<:Real}
    # Scale uniformly in volume
    u = rand(rng, T)
    r = R * cbrt(u)

    # Uniform point on unit sphere surface
    cosθ = 2 * rand(rng, T) - one(T)
    sinθ = sqrt(max(zero(T), one(T) - cosθ^2)) # max handles tiny floating-point rounding issues

    ϕ = T(2π) * rand(rng, T)
    sinϕ, cosϕ = sincos(ϕ)

    x = r * sinθ * cosϕ
    y = r * sinθ * sinϕ
    z = r * cosθ

    return (x + center[1], y + center[2], z + center[3])
end

# Convenience fallbacks
random_point_in_sphere(R::Real=1.0, center::NTuple{3,T}=(zero(T),zero(T),zero(T))) where {T<:Real} = random_point_in_sphere(Random.default_rng(), R, center)
random_point_in_sphere(R::Real=1.0) = random_point_in_sphere(Random.default_rng(), R, (0., 0., 0.))
random_point_in_sphere(rng::AbstractRNG) = random_point_in_sphere(rng, 1.0, (0., 0., 0.))

"""
    poisson_mean(x_cm; activity_Bq_per_m3=1400.0, r_m=0.5, vd_cm_per_s=1.57e5, max_drift_cm=343.0)

Calculate the expected mean number of Ar39 random coincidences (Poisson λ) 
within a spherical volume of radius `r_m` (in meters) over the readout drift window.

# Arguments
- `x_cm`: Event position in the drift coordinate [cm].
- `activity_Bq_per_m3`: Volumetric activity of Ar39 [Bq/m³] (~1400 Bq/m³ for natural LAr).
- `r_m`: Search sphere radius [meters].
- `vd_cm_per_s`: LAr drift velocity [cm/s] (1.57e5 cm/s = 1.57 mm/µs).
- `max_drift_cm`: Total drift length from anode to cathode [cm] (e.g., 343 cm for DUNE).
"""
function poisson_mean(x_cm::Real;
                      activity_Bq_per_m3::Real = 1400.0, # ~1 Bq/kg * 1400 kg/m³
                      r_m::Real = 0.5,                  # Radius in meters
                      vd_cm_per_s::Real = 1.57e5,       # 1.57 mm/µs
                      max_drift_cm::Real = 343.0)

    # 1. Calculate drift distance and time window (in seconds)
    drift_distance_cm = max_drift_cm - abs(x_cm)
    drift_time_s = drift_distance_cm / vd_cm_per_s

    # 2. Volume in m³
    volume_m3 = (4/3) * π * r_m^3

    # 3. Expected count λ = Activity * Volume * Time
    λ = activity_Bq_per_m3 * volume_m3 * drift_time_s

    return max(0.0, λ) # Ensure non-negative
end


"""
    fC_to_MeV(q::Vector{<:AbstractFloat}, E::Float64)

Convert charge values (in femtocoulombs, fC) to energy (in MeV) using the ArgoNEUT 2013 calibration method (JINST 8 P08005).

# Arguments
- `q`: Vector of charge values in femtocoulombs (fC).
- `E`: Electric field strength in volts per centimeter (kV/cm).

# Returns
- Vector of energy values in mega-electronvolts (MeV).

# Details
The conversion follows the recombination model:
E = (exp(q * β * W / q_e) - α) / β
where:
- β = 0.212 / 1.3849 / E (recombination parameter),
- W = 23.6e-6 MeV (work function for liquid argon),
- q_e = 1.604e-4 fC (electron charge in fC),
- α = 0.93 (recombination constant).

# References
- ArgoNEUT 2013, JINST 8 P08005: [https://doi.org/10.1088/1748-0221/8/08/P08005](https://doi.org/10.1088/1748-0221/8/08/P08005)
"""
function fC_to_MeV(q::Vector{<:AbstractFloat}, E::Float64)
    betarhoe = 0.212 / 1.3849 / E
    qe = 1.604e-4
    W = 23.6e-6
    alpha = 0.93

    return [(exp(x * betarhoe * W / qe) - alpha) / betarhoe for x in q]
end

"""
    plot_detector_planes(z_height = 338.5; alpha = 0.4)

Plot the detector planes (top, bottom, and cathode) at the specified `z_height`.

# Arguments
- `z_height`: The height of the top and bottom planes.
- `alpha`: The transparency of the planes.

# Returns
- `plt`: The plot object.
"""
function plot_detector_planes(z_height = 338.5; alpha = 0.4)
    x_range = -337.5:50:337.5
    y_range = 0:50:300
    x = [i for i in x_range, j in y_range]
    y = [j for i in x_range, j in y_range]

    top_plane = fill(z_height, length(x_range), length(y_range))
    bottom_plane = fill(-z_height, length(x_range), length(y_range))
    cathode = fill(0.0, length(x_range), length(y_range))

    plt = plot(legend=false, colorbar=false)
    surface!(plt, x, y, top_plane; color=:orange, alpha=alpha, linecolor=:orange)
    surface!(plt, x, y, bottom_plane; color=:orange, alpha=alpha, linecolor=:orange)
    surface!(plt, x, y, cathode; color=:black, alpha=alpha, linecolor=:black)

    return plt
end

"""
    plot_detector_planes_CRPs(z_height = 340.64, alpha = 0.4)

Plot the detector planes for the CRP (Cathode Readout Planes) system.

# Arguments
- `z_height::Float64`: The z-coordinate height of the top and bottom planes (default: 340.64 cm).
- `alpha::Float64`: The transparency level of the planes (default: 0.4).

# Returns
- `plt`: A 3D plot object displaying the top, bottom, and cathode planes of the detector.

# Details
- The function generates a 3D visualization of the detector planes:
  - Two top planes (left and right)
  - Two bottom planes (left and right)
  - A central cathode plane
- The x and y ranges are defined to cover the detector area, and the planes are colored and styled for clarity.
- The plot is returned without a legend or colorbar, with labeled axes.
"""
function plot_detector_planes_CRPs(z_height = 340.64, alpha = 0.4)
    # Define x and y ranges for the detector planes
    x_range_l = -340.5:20:-0.5   # Left x-range
    x_range_r = 0.5:20:340.5     # Right x-range
    x_range   = -340:50:340      # Full x-range for cathode
    y_range   = 0.0:50:300.0      # y-range

    # Generate meshgrid-like coordinates for each plane
    x_l = [i for i in x_range_l, j in y_range]  # Left x-coordinates
    x_r = [i for i in x_range_r, j in y_range]  # Right x-coordinates
    x   = [i for i in x_range,   j in y_range]  # Full x-coordinates for cathode

    y_l = [j for i in x_range_l, j in y_range]  # Left y-coordinates
    y_r = [j for i in x_range_r, j in y_range]  # Right y-coordinates
    y   = [j for i in x_range,   j in y_range]  # Full y-coordinates for cathode

    # Create z-coordinate matrices for each plane
    top_plane_l    = fill(z_height, length(x_range_l), length(y_range))    # Left top plane
    top_plane_r    = fill(z_height, length(x_range_r), length(y_range))    # Right top plane
    bottom_plane_l = fill(-z_height, length(x_range_l), length(y_range))  # Left bottom plane
    bottom_plane_r = fill(-z_height, length(x_range_r), length(y_range))  # Right bottom plane
    cathode_l      = fill(0.0, length(x_range_l), length(y_range)) #Cathode left
    cathode_r      = fill(0.0, length(x_range_r), length(y_range)) #Cathode right
    #cathode        = fill(0.0, length(x_range), length(y_range))          # Cathode plane

    # Initialize the plot with labels and styling
    plt = plot(
        legend = false,
        colorbar = false,
        aspect_ratio=:equal,
        xlabel = "y [cm]",
        ylabel = "z [cm]",
        zlabel = "x [cm]",
        framestyle = :box
    )

    # Plot each plane with specified colors and transparency
    surface!(plt, x_l, y_l, top_plane_l;    color = :orangered4, alpha = alpha, linecolor = :orange3)
    surface!(plt, x_r, y_r, top_plane_r;    color = :orange,     alpha = alpha, linecolor = :orange)
    surface!(plt, x_l, y_l, bottom_plane_l; color = :orangered4, alpha = alpha, linecolor = :orange3)
    surface!(plt, x_r, y_r, bottom_plane_r; color = :orange,     alpha = alpha, linecolor = :orange)
    surface!(plt, x_l, y_l,  cathode_l;      color = :black,      alpha = alpha, linecolor = :black)
    surface!(plt, x_r, y_r,  cathode_r;      color = :grey3,      alpha = alpha, linecolor = :black)

    side_arapuca = 58.8
    half_side = side_arapuca / 2

    pds_x_center = [290.35, 123.35, 42.6, 209.1,
                    -46.65, -213.15, -213.15, -127.9]

    pds_y_center = [187.275, 258.525, 112.025, 40.775,
                    187.275, 258.525, 112.025, 40.775]

    pds_z_center = zeros(length(pds_y_center))

    # Draw each ARAPUCA as a square in the YZ plane
    for i in eachindex(pds_y_center)

        yc = pds_y_center[i]
        zc = pds_z_center[i]
        xc = pds_x_center[i]

        # Square corners
        println(xc+half_side)
        x_square = [xc-half_side, xc+half_side,
                    xc+half_side, xc-half_side]

        y_square = [yc-half_side, yc-half_side,
                    yc+half_side, yc+half_side]

        z_square = fill(zc, 4)

        # Close the square
        push!(y_square, y_square[1])
        push!(z_square, z_square[1])
        push!(x_square, x_square[1])

        # Plot the ARAPUCA
        plot3d!(
            plt,
            x_square, y_square, z_square;
            color = :deepskyblue,
            linewidth = 2.5,
            label = false
        )
    end

    return plt
end


"""
    fit_line_3d(x, y, z)

Fit a 3D line to the data points `(x, y, z)` using PCA.

# Arguments
- `x`, `y`, `z`: Vectors of coordinates for the points.

# Returns
- `point_on_line`: A point on the fitted line (the mean of the input points).
- `direction`: The direction vector of the fitted line.
- `rms_residual`: The root-mean-square of the perpendicular distances from the points to the line.
"""
function fit_line_3d(x, y, z)
    points = hcat(x, y, z)
    mean_point = mean(points, dims=1)
    centered_points = points .- mean_point
    cov_matrix = cov(centered_points)
    eig = eigen(cov_matrix)
    direction = eig.vectors[:, argmax(eig.values)]
    point_on_line = vec(mean(points, dims=1))

    # Compute fit quality
    residuals = [p - project_point_to_line(p, point_on_line, direction) for p in eachrow(points)]
    d_perp = [norm(r) for r in residuals]
    rms_residual = sqrt(mean(d_perp .^ 2))

    return point_on_line, direction, rms_residual
end

"""
    project_point_to_line(p, p0, v)

Project a 3D point `p` onto the line defined by `p0` and direction vector `v`.

# Arguments
- `p`: The point to project.
- `p0`: A point on the line.
- `v`: The direction vector of the line, should be unitary but it's normalized in the function in case it's not

# Returns
- The projected point on the line.
"""
function project_point_to_line(p, p0, v)
    t = dot(p - p0, v) / dot(v, v)
    return p0 + t * v
end

"""
    compute_residuals(points::AbstractMatrix, p0, v)

Compute the residuals and perpendicular distances from each point in `points` to the line defined by `p0` and direction vector `v`.

# Arguments
- `points`: An `N × 3` matrix of 3D points.
- `p0`: A point on the line.
- `v`: The direction vector of the line.

# Returns
- `residuals`: An `N × 3` matrix of residual vectors.
- `distances`: A vector of perpendicular distances from each point to the line.
"""
function compute_residuals(points::AbstractMatrix, p0, v)
    N = size(points, 1)
    residuals = zeros(N, 3)
    distances = zeros(N)

    for i in 1:N
        p = vec(points[i, :])
        p_proj = project_point_to_line(p, p0, v)
        r = p - p_proj

        residuals[i, :] .= r
        distances[i] = norm(r)
    end

    return residuals, distances
end

"""
    prepare_data_for_fit(df::AbstractDataFrame, z_value)

Prepare a DataFrame for 3D linear fitting by adjusting the `z` values and filtering rows based on a specified range.

# Arguments
- `df`: The input DataFrame containing the data.
- `z_value`: The value to add to the `z` column.

# Returns
- `filtered_df`: The filtered DataFrame where `z` values are within the range `[z_min, z_max]`.
"""
function prepare_data_for_fit(df::AbstractDataFrame, z_value)
    df.z .+= z_value
    z_max = 338.0
    z_min = 288.0
    if minimum(df.z) < -10.0
        z_min = -338.0
        z_max = -288.0
    end
    # Filter rows where z is within the specified range
    filtered_df = df[(df.z .>= z_min) .& (df.z .<= z_max), :]
    return filtered_df
end


"""
    reconstruct_low_e_hit(Q_fC;R_avg)

Best for hits < 10 MeV where dx is uncertain. 
Uses the 'MIP-limit' recombination rather than local dQ/dx.
R_avg set to 0.57 based on protoDUNE-HD with Bi-207 result
"""
function reconstruct_low_e_hit(Q_fC;R_avg=0.57)
    # Constants
    W_ion = 23.6e-6  # MeV/e-
    fC_to_e = 6241.5
    
    # 1. Assume the electron is a MIP (dE/dx ~ 2.12 MeV/cm)
    # At 0.45 kV/cm, the recombination factor R is ~0.635
    # (Calculated using Birks with ICARUS params)
    #R_avg = 0.635 
    #R_avg = 0.57 #From ProtoDUNE-HD + Bi-207 estimation
    
    # 2. Convert total collected charge directly to Energy
    Energy_MeV = (Q_fC * fC_to_e * W_ion) / R_avg
    
    return Energy_MeV
end

raw"""
    select_fiducial(results; kwargs...)

Apply spatial, temporal, and hit-multiplicity fiducial volume cuts to reconstructed clustering results.

# Arguments
- `results`: A `NamedTuple` or `DataFrame` containing reconstructed cluster properties 
  (expects fields `bx`, `by`, `bz`, `charges`, `nhits`, `file_id`, and `times` or `t_hits`).

# Keyword Arguments
- `xlow::Float64`: Lower bound for X position (default: `-250.0`).
- `xhigh::Float64`: Upper bound for X position (default: `300.0`).
- `ylow::Float64`: Lower bound for Y position (default: `25.0`).
- `yhigh::Float64`: Upper bound for Y position (default: `275.0`).
- `tmin::Float64`: Minimum cluster timestamp (default: `5.0`).
- `tmax::Float64`: Maximum cluster timestamp (default: `2500.0`).
- `nMinHits::Int`: Minimum number of hits in cluster, inclusive (default: `1`).
- `nMaxHits::Int`: Maximum number of hits in cluster, inclusive (default: `10`).

# Returns
- A `NamedTuple` containing the filtered sub-vectors for all cluster variables.
"""
function select_fiducial(results;
    xlow::Float64 = -250.0,
    xhigh::Float64 = 300.0,
    ylow::Float64 = 25.0,
    yhigh::Float64 = 275.0,
    tmin::Float64 = 5.0,
    tmax::Float64 = 2500.0,
    nMinHits::Int = 1,
    nMaxHits::Int = 10
)
    # Handle field naming flexibility (t_hits from clustering vs times)
    times_vec = hasproperty(results, :times) ? results.times : results.t_hits

    # Compute boolean selection mask across all fiducial parameters
    mask = (results.bx .>= xlow) .&&
           (results.bx .<= xhigh) .&&
           (results.by .>= ylow) .&&
           (results.by .<= yhigh) .&&
           (times_vec .>= tmin) .&&
           (times_vec .<= tmax) .&&
           (results.nhits .>= nMinHits) .&&
           (results.nhits .<= nMaxHits)

    # Return filtered sub-arrays in a new NamedTuple
    return (
        charges = results.charges[mask],
        nhits   = results.nhits[mask],
        times   = times_vec[mask],
        bx      = results.bx[mask],
        by      = results.by[mask],
        bz      = results.bz[mask],
        file_id = hasproperty(results, :file_id) ? results.file_id[mask] : Int[]
    )
end
