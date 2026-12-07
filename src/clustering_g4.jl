raw"""
function mix_signal_background(signal::AbstractDataFrame, ar39_library::Vector{DataFrame}; radius_cm::Float64 = 50.0, drift_axis::Symbol = :x) -> DataFrame

Overlays simulated Ar-39 radiological background decays onto a Geant4 signal event DataFrame.

# Arguments
- `signal::DataFrame`: DataFrame containing Monte Carlo signal hits (must contain columns `:x`, `:y`, `:z`, `:t`, `:evt`).
- `ar39_library::Vector{DataFrame}`: Pre-generated library of individual $^{39}\text{Ar}$ decay topologies from Geant4.
- `radius::Float64=50.0`: Radius of the spherical bounding region (in cm) around the signal vertex where background decays are injected.
-  `drift_axis::Symbol = :x`: Drift coordinate

# Returns
- `DataFrame`: Combined DataFrame containing both original signal hits and injected background hits.

# Geant4 Timing Note
- Pure Geant4 primary radioactive decays generate global timestamps based on $^{39}\text{Ar}$'s half-life (269 years).
- To simulate an accidental pile-up within the same TPC drift window, all injected background hits have their timestamps aligned to the signal reference time `t0`.
"""
function mix_signal_background(
    signal::AbstractDataFrame,
    ar39_library::Vector{DataFrame};
    radius_cm::Float64 = 50.0,
    drift_axis::Symbol = :x
)

    isempty(signal) && return copy(signal)

    # Validate drift coordinate
    drift_axis ∈ (:x, :y, :z) ||
        throw(ArgumentError("drift_axis must be :x, :y or :z"))

    # 1. Compute signal spatial barycenter and reference time (t0)
    x0 = mean(signal.x)
    y0 = mean(signal.y)
    z0 = mean(signal.z)
    t0 = mean(signal.t)

    # Drift coordinate used to estimate accidental Ar39 rate
    drift_pos = if drift_axis === :x
        x0
    elseif drift_axis === :y
        y0
    else
        z0
    end

    # 2. Compute expected number of accidental Ar39 decays
    λ = poisson_mean(drift_pos; r_m = radius_cm / 100.0)

    # 3. Sample number of accidental background decays
    N = rand(Poisson(λ))

    N == 0 && return copy(signal)

    # Preallocate output DataFrames
    frames_to_combine = Vector{DataFrame}(undef, N + 1)
    frames_to_combine[1] = copy(signal)

    evt_id = signal.evt[1]

    # 4. Inject N Ar39 decay topologies
    for i in 1:N

        # Copy one Ar39 event from the library
        ar = copy(rand(ar39_library))

        # Random interaction point inside the search sphere
        dx, dy, dz = random_point_in_sphere(radius_cm)

        target_x = x0 + dx
        target_y = y0 + dy
        target_z = z0 + dz

        # Compute translation
        Δx = target_x - ar.x[1]
        Δy = target_y - ar.y[1]
        Δz = target_z - ar.z[1]

        # Translate hits (in-place)
        ar.x .+= Δx
        ar.y .+= Δy
        ar.z .+= Δz

        # Align in time and assign event ID (in-place)
        ar.t .= t0
        ar.evt .= evt_id

        frames_to_combine[i + 1] = ar
    end

    return vcat(frames_to_combine...)
end

"""
function mix_signal_off_coincidence(signal::AbstractDataFrame, OFF_library::Vector{Float64}; radius_cm::Float64 = 50.0, drift_axis::Symbol = :x, off_activity_per_m3::Float64 = 244.40) -> DataFrame

Overlays OFF coincidence background in ProtoDUNE-VD onto a Geant4 signal event DataFrame.

# Arguments
- `signal::DataFrame`: DataFrame containing Monte Carlo signal hits (must contain columns `:x`, `:y`, `:z`, `:t`, `:evt`).
- `OFF_library::Vector{Float64}`: Library of OFF coincidence single hits energies reconstructed with LARDON.
- `radius::Float64=50.0`: Radius of the spherical bounding region (in cm) around the signal vertex where background decays are injected.
-  `drift_axis::Symbol = :x`: Drift coordinate

# Returns
- `DataFrame`: Combined DataFrame containing both original signal hits and injected background hits.
"""
function mix_signal_off_coincidence(signal::AbstractDataFrame, OFF_library::Vector{Float64};
    radius_cm::Float64 = 50.0, 
    drift_axis::Symbol = :x,
    off_activity_per_m3::Float64 = 244.40, # Hz/m^3
    )
    
    # !! Operating at Single hits level !!

    mix_signal = copy(signal)

    drift_axis ∈ (:x, :y, :z) ||
        throw(ArgumentError("drift_axis must be :x, :y or :z"))

    i_Emax = argmax(signal.E)

    x0 = signal.x[i_Emax]
    y0 = signal.y[i_Emax]
    z0 = signal.z[i_Emax]
    t0 = signal.t[i_Emax]

    # Drift coordinate used to estimate accidental Ar39 rate
    drift_pos = if drift_axis === :x
        x0
    elseif drift_axis === :y
        y0
    else
        z0
    end

    # Compute expected number of accidental Ar39 decays
    λ = poisson_mean(drift_pos;
                    activity_Bq_per_m3=off_activity_per_m3,
                    r_m=radius_cm/1e2)

    N = rand(Poisson(λ))

    N == 0 && return copy(signal)

    for i in 1:N
        x, y, z = random_point_in_sphere(radius_cm, (x0, y0, z0))
        t = t0
        e = rand(OFF_library)
        
        OFF = DataFrame(
            E = e,
            x = x,
            y = y,
            z = z,
            t = t,
        )
        append!(mix_signal, OFF)
    end
    return mix_signal
end


"""
function get_clusters_energy_of_evt(data_Ar::AbstractDataFrame,radius::Float64)
function to make the information of energy of each cluster of one event
It receives the dataframe from G4 of a single event and a radius in cm and returns the energy of each cluster
"""
function get_clusters_energy_of_evt(data_Ar::AbstractDataFrame, radius::Float64)
    # Collect energy contributions for each cluster
    cluster_energies = Float64[]

    # If there are few data points, consider all as a single cluster
    if size(data_Ar, 1) <= 3
        total_energy = sum(data_Ar.E)
        push!(cluster_energies, total_energy)
    else
        # Apply DBSCAN clustering on the spatial coordinates (columns 2 to 4)
        spatial_coords = Matrix(permutedims(data_Ar[:, [:x, :y, :z]]))
        clustering = dbscan(spatial_coords, radius, min_neighbors=1, min_cluster_size=1)

        # Loop over clusters
        for iCluster in clustering.clusters
            #Loop over all hits in cluster to compute total cluster energy
            jIndex = iCluster.core_indices
            Ecluster = sum(data_Ar[jIndex,:E])
            push!(cluster_energies,Ecluster)
        end
    end

    return cluster_energies
end

#_______________________________________________________________________________________________________________________
"""
function get_clusters_vertex_and_energy_of_evt_space_time(data_Ar::AbstractDataFrame, radius::Float64)
Similar to get_clusters_vertex_and_energy_of_evt but using the time coordinate to better differentiate hits
that are produced by long time decays. 
Time coordinate (in us) is converted to a fourth coordinate assuming a drift time of 0.1601 cm/us (expected value at 500 V/cm) 
"""
function get_clusters_vertex_and_energy_of_evt_space_time(data_Ar::AbstractDataFrame, radius::Float64)
    # Collect energy and coordinate information for each cluster
    cluster_energies = AbstractFloat[]
    cluster_centers = Vector{<:AbstractFloat}[]  # To store the average coordinates (x, y, z) of each cluster
    t_to_cm_at_500V_cm = 0.1601
    # If there are few data points, consider all as a single cluster
    if size(data_Ar, 1) <= 3
        total_energy = sum(data_Ar.E)
        avg_coords = [mean(data_Ar.x), mean(data_Ar.y), mean(data_Ar.z), t_to_cm_at_500V_cm*mean(data_Ar.t)]
        push!(cluster_energies, total_energy)
        push!(cluster_centers, avg_coords)
    else
        # Apply DBSCAN clustering on the spatial coordinates including time (:x, :y, :z, :t)
        spatial_coords = Matrix(permutedims(data_Ar[:, [:x, :y, :z]]))
        t_coords = Matrix(permutedims(data_Ar[:, [:t]])) * t_to_cm_at_500V_cm
        space_time_coords = vcat(spatial_coords,t_coords)
        clustering = dbscan(space_time_coords, radius, min_neighbors=1, min_cluster_size=1)

        # Loop over clusters
        for iCluster in clustering.clusters
            #Loop over all hits in cluster to compute total cluster energy
            jIndex = iCluster.core_indices
            cluster_data = data_Ar[jIndex, :]
            Ecluster = sum(cluster_data.E)
            avg_coords = [mean(cluster_data.x), mean(cluster_data.y), mean(cluster_data.z), t_to_cm_at_500V_cm*mean(cluster_data.t)]
            push!(cluster_energies,Ecluster)
            push!(cluster_centers,avg_coords)
        end
    end

    return cluster_energies, cluster_centers
end
#_______________________________________________________________________________________________________________________

"""
function find_n_clusters_in_radius(vector_E::Vector{AbstractFloat}, vector_Coords::Vector{Vector{<:AbstractFloat}}, Threshold::Float64 = 1000, radius::Float64=100.)
function to get the the number of clusters above a given threshold in a given radius
"""
function find_n_clusters_in_radius(vector_E::Vector{AbstractFloat}, vector_Coords::Vector{Vector{<:AbstractFloat}}, Threshold::Float64 = 1000, radius::Float64=100.)
    # Find the index of the maximum energy value in vector_E
    i_max_E = argmax(vector_E)  
    
    # Count the number of elements that meet both conditions:
    # 1. Their energy value is greater than the given Threshold.
    # 2. Their Euclidean distance from the max-energy point is within the given radius.
    return count(i -> vector_E[i] > Threshold && euclidean(vector_Coords[i],vector_Coords[i_max_E]) < radius, 
                 eachindex(vector_E))
end
#_______________________________________________________________________________________________________________________

"""
function get_clusters_vertex_and_energy_of_evt(data_Ar::AbstractDataFrame, radius::Float64)
Function to get the energy and average position of each cluster
It receives the event data frame and the radius for the clsutering
"""
function get_clusters_vertex_and_energy_of_evt(data_Ar::AbstractDataFrame, radius::Float64)
    # Collect energy and coordinate information for each cluster
    cluster_energies = AbstractFloat[]
    cluster_centers = Vector{<:AbstractFloat}[]  # To store the average coordinates (x, y, z) of each cluster

    # If there are few data points, consider all as a single cluster
    if size(data_Ar, 1) <= 3
        total_energy = sum(data_Ar.E)
        avg_coords = [mean(data_Ar.x), mean(data_Ar.y), mean(data_Ar.z)]
        push!(cluster_energies, total_energy)
        push!(cluster_centers, avg_coords)
    else
        # Apply DBSCAN clustering on the spatial coordinates (:x, :y, :z)
        spatial_coords = Matrix(permutedims(data_Ar[:, [:x, :y, :z]]))
        clustering = dbscan(spatial_coords, radius, min_neighbors=1, min_cluster_size=1)

        # Loop over clusters
        for iCluster in clustering.clusters
            #Loop over all hits in cluster to compute total cluster energy
            jIndex = iCluster.core_indices
            cluster_data = data_Ar[jIndex, :]
            Ecluster = sum(cluster_data.E)
            avg_coords = [mean(cluster_data.x), mean(cluster_data.y), mean(cluster_data.z)]
            push!(cluster_energies,Ecluster)
            push!(cluster_centers,avg_coords)
        end
    end

    return cluster_energies, cluster_centers
end
#_______________________________________________________________________________________________________________________

"""
	get_clusters_vertex_and_energy_of_evt(data_Ar::SubDataFrame{DataFrame, DataFrames.Index, UnitRange{Int64}}, radius::Float64)
Same as before to ensure compatability with @view usage
"""
function get_clusters_vertex_and_energy_of_evt(data_Ar::SubDataFrame{DataFrame, DataFrames.Index, UnitRange{Int64}}, radius::Float64)
    # Collect energy and coordinate information for each cluster
    cluster_energies = AbstractFloat[]
    cluster_centers = Vector{<:AbstractFloat}[]  # To store the average coordinates (x, y, z) of each cluster

    # If there are few data points, consider all as a single cluster
    if size(data_Ar, 1) <= 3
        total_energy = sum(data_Ar.E)
        avg_coords = [mean(data_Ar.x), mean(data_Ar.y), mean(data_Ar.z)]
        push!(cluster_energies, total_energy)
        push!(cluster_centers, avg_coords)
    else
        # Apply DBSCAN clustering on the spatial coordinates (:x, :y, :z)
        spatial_coords = Matrix(permutedims(data_Ar[:, [:x, :y, :z]]))
        clustering = dbscan(spatial_coords, radius, min_neighbors=1, min_cluster_size=1)

        # Loop over clusters
        for iCluster in clustering.clusters
            #Loop over all hits in cluster to compute total cluster energy
            jIndex = iCluster.core_indices
            cluster_data = data_Ar[jIndex, :]
            Ecluster = sum(cluster_data.E)
            avg_coords = [mean(cluster_data.x), mean(cluster_data.y), mean(cluster_data.z)]
            push!(cluster_energies,Ecluster)
            push!(cluster_centers,avg_coords)
        end
    end

    return cluster_energies, cluster_centers
end
#_______________________________________________________________________________________________________________________

"""
function cluster_energy_Max(df::DataFrame,radius::Float64)
function to get the cluster with the highest energy.
It accepts a DataFrame for df and a Float for radius (in centimeters). It returns a DataFrame with the number of the event and the energy of the cluster.
"""
function E_MainCluster(df::DataFrame,radius::Float64,Emin::Float64)
    df_Info = DataFrame(evt = Int32[], E_max = Float32[])
    Index_evts = get_evts_index(df)
    
    for (evt_id, first, last) in eachrow(Index_evts)
        data_Ar = df[first:last, :]
        
	if size(data_Ar, 1) <= 3 && sum(data_Ar[:, :E]) > Emin
            push!(df_Info, [data_Ar[1, :evt], sum(data_Ar[:, :E])])
               
        elseif length(data_Ar[:,2]) > 3
        
            clustering = dbscan(Matrix(permutedims(data_Ar[:,2:4])), radius, min_neighbors = 1, min_cluster_size = 1)
            E_c = 0
            
            for a in clustering.clusters
                Ep = 0.
                for index_c in a.core_indices
                    Ep +=data_Ar[index_c,:E]
                end
                if Ep > E_c                
                    E_c = Ep
                end        
            end
            if E_c > Emin
            	push!(df_Info,[data_Ar[1,:evt], E_c])
            end
        end
    end
    return df_Info
end
#_______________________________________________________________________________________________________________________

"""
function E_MainCluster_and_NbrofDiscrimination_Emin(df_Ula::DataFrame,radius::Float64,Emin::Float64,limit::Float64,option::Bool)
function to select the clusters with the highest-energy and with no event between them and the limit variable. All clusters under Emin are removed.
It accepts a DataFrame for df_Ula, a Float for radius and limit (in centimeters), a float for Emin (in keV) and a Boolen for option. 
If option is True, it returns a DataFrame with the number of the event and the energy of the cluster. If option is false, it returns the number of events rejected and the number of initial events.
"""
function E_MainCluster_and_NbrofDiscrimination_Emin(df_Ula::DataFrame, radius::Float64, Emin::Float64, limit::Float64, option::Bool)
    df_Info = DataFrame(evt = Int32[], E_max = Float32[])
    Index_evts = get_evts_index(df_Ula)
    nbr_evt_rejected = 0
    t_scale = 0.1601

    for (evt_id, first, last) in eachrow(Index_evts)
        data_Ar = df_Ula[first:last, :]

        if size(data_Ar, 1) <= 3 && sum(data_Ar[:, :E]) > Emin
            option && push!(df_Info, [data_Ar[1, :evt], sum(data_Ar[:, :E])])
            continue
        end

        coords = vcat(permutedims(Matrix(data_Ar[:, [:x, :y, :z]])),
                      permutedims(Matrix(data_Ar[:, [:t]])) * t_scale)
        clusters = dbscan(coords, radius, min_neighbors=1, min_cluster_size=1)

        data = [ [sum(data_Ar[c.core_indices, :E]) mean(data_Ar[c.core_indices, :x]) mean(data_Ar[c.core_indices, :y]) mean(data_Ar[c.core_indices, :z])] for c in clusters.clusters if sum(data_Ar[c.core_indices, :E]) > Emin ]

        if isempty(data)
            nbr_evt_rejected += 1
            continue
        end

        data = vcat(data...)
        main_idx = argmax(data[:, 1])
        main_cluster = data[main_idx, :]
        others = data[setdiff(1:end, main_idx), :]

        too_close = any(sqrt(sum((main_cluster[2:4] .- row[2:4]).^2)) < limit for row in eachrow(others))

        if too_close
            nbr_evt_rejected += 1
        elseif option
            push!(df_Info, [data_Ar[1, :evt], main_cluster[1]])
        end
    end

    return option ? df_Info : (nbr_evt_rejected, length(Index_evts[:,1]))
end

#_______________________________________________________________________________________________________________________
"""
function Condition_Cluster_Max_Emin_ArCascade(df_Ula::DataFrame,radius::Float64,Emin::Float64,limit::Float64,option::Bool, n_Ar_info::Vector{Int64},t_n_Ar_info::Vector{<:Real})
function to select the clusters coming from the n-Ar cascade, with the highest-energy and with no event between them and the limit variable. All clusters under Emin are removed.
It accepts a DataFrame for df_Ula, a Float for radius and limit (in centimeters), a float for Emin (in keV) and a Boolen for option. 
If option is True, it returns a DataFrame with the number of the event and the energy of the cluster. If option is false, it returns the number of events rejected and the number of initial events.
"""
function E_MainCluster_and_NbrofDiscrimination_Emin_ArCascade(df_Ula::DataFrame, radius::Float64, Emin::Float64, limit::Float64, option::Bool, n_Ar_info::Vector{Int64},t_n_Ar_info::Vector{<:Real})
    df_Info = DataFrame(evt = Int32[], E_max = Float32[])
    
    Index_evts = get_evts_index(df_Ula)
    
    nbr_evt_rejected = 0
    t_scale = 0.1601

    for (evt_id, first, last) in eachrow(Index_evts)
        
        data_Ar_all = df_Ula[first:last, :]

        if n_Ar_info[evt_id+1] == 1
            
            t_capture_Ar = t_n_Ar_info[evt_id+1] 
            lower_bound = t_capture_Ar - 100
            upper_bound = t_capture_Ar + 100
            
            data_Ar = data_Ar_all[(data_Ar_all[:, :t] .> lower_bound) .& (data_Ar_all[:, :t] .< upper_bound), :]
            
            if (1 <= size(data_Ar, 1) <= 3) && sum(data_Ar[:, :E]) > Emin
                option && push!(df_Info, [data_Ar[1, :evt] sum(data_Ar[:, :E])])
                continue
            end

            coords = vcat(permutedims(Matrix(data_Ar[:, [:x, :y, :z]])),
                      permutedims(Matrix(data_Ar[:, [:t]])) * t_scale)
            clusters = dbscan(coords, radius, min_neighbors=1, min_cluster_size=1)

            data = [ [sum(data_Ar[c.core_indices, :E]) mean(data_Ar[c.core_indices, :x]) mean(data_Ar[c.core_indices, :y]) mean(data_Ar[c.core_indices, :z])] for c in clusters.clusters if sum(data_Ar[c.core_indices, :E]) > Emin ]

            if isempty(data)
                nbr_evt_rejected += 1
                continue
            end

            data = vcat(data...)
            main_idx = argmax(data[:, 1])
            main_cluster = data[main_idx, :]
            others = data[setdiff(1:end, main_idx), :]

            too_close = any(sqrt(sum((main_cluster[2:4] .- row[2:4]).^2)) < limit for row in eachrow(others))

            if too_close
                nbr_evt_rejected += 1
            elseif option
                push!(df_Info, [data_Ar[1, :evt], main_cluster[1]])
            end        
        end
    end
    return option ? df_Info : (nbr_evt_rejected, length(Index_evts[:,1]))
end

#_______________________________________________________________________________________________________________________

"""
function nbr_cluster(df::DataFrame,radius::Float64)
function to get the number of cluster of an ULALAP event.
It accepts a DataFrame for df_Ula, a Float for radius. 
It returns a DataFrame with the event index and the number of cluster.
"""
function nbr_cluster(df::DataFrame,radius::Float64)
    df_Info = DataFrame(evt = Int32[], nbr_cl = Int32[])
    Index_evts = get_evts_index(df)
    for i in 1:1:length(Index_evts[:,1])
        first = Index_evts[i,2]
        last  = Index_evts[i,3]
        data_Ar = df[first:last,:]
        if length(data_Ar[:,2]) > 3
            clustering = dbscan(Matrix(permutedims(data_Ar[:,2:4])), radius, min_neighbors = 1, min_cluster_size = 1)
            push!(df_Info,[data_Ar[1,:evt], length(clustering.clusters)])
        end
    end
    return df_Info
end
#_______________________________________________________________________________________________________________________

"""
function process_clustering_neutron_file(df::DataFrame,radius::Float64,n_Ar_info::Vector{Int64},t_n_Ar_info::Vector{<:Real})
function to process a neutron file. It needs the ulalap file, the radius to use in the cluster, and the info about the capture
it will return the energy of clusters as well as the maximum energy of each cluster
"""
function process_clustering_neutron_file(df::DataFrame,radius::Float64,n_Ar_info::Vector{Int64},t_n_Ar_info::Vector{<:Real})
    clusters_info_E = Vector{<:AbstractFloat}[]
    clusters_info_max_E = AbstractFloat[]
    clusters_info_E_pre_post = Vector{<:AbstractFloat}[]
    clusters_info_max_E_pre_post = AbstractFloat[]
    clusters_info_E_other = Vector{<:AbstractFloat}[]
    clusters_info_max_E_other = AbstractFloat[]
    Index_evts = get_evts_index(df)
    #loop over all the events in the file
    for i in 1:1:length(Index_evts[:,1])
        i_evt = Index_evts[i,1] + 1 #since the index in geant4 starts at 0
        first = Index_evts[i,2]
        last  = Index_evts[i,3]
        data_Ar_all = @view df[first:last,:] #view to avoid copy
        #When the capture takes place in Argon
        if n_Ar_info[i_evt] == 1
            t_capture_Ar = t_n_Ar_info[i_evt]
            #n-Ar capture gammas
	    # Define the time window
            lower_bound = t_capture_Ar - 100
            upper_bound = t_capture_Ar + 100
	    #Select time of neutron capture to avoid mixing with post capture activity from radioactivation
	    data_Ar = data_Ar_all[(data_Ar_all[:, :t] .> lower_bound) .& (data_Ar_all[:, :t] .< upper_bound), :]
            cl_all = get_clusters_energy_of_evt(data_Ar,radius)
            push!(clusters_info_E,cl_all)
            push!(clusters_info_max_E,maximum(cl_all))
            #had ellastic excitation gammas before n capture
            data_pre = data_Ar_all[data_Ar_all[:,:t] .< lower_bound,:]
            cl_all = get_clusters_energy_of_evt(data_pre,radius)
            push!(clusters_info_E_pre_post,cl_all)
            push!(clusters_info_max_E_pre_post,maximum(cl_all))
            #n-Ar radioactivation gammas
            data_post = data_Ar_all[data_Ar_all[:,:t] .> upper_bound,:]
            cl_all = get_clusters_energy_of_evt(data_post,radius)
            push!(clusters_info_E_pre_post,cl_all)
            push!(clusters_info_max_E_pre_post,maximum(cl_all))
        #When the capture take place elsewhere but with deposited energy in Argon
        else
            cl_all = get_clusters_energy_of_evt(data_Ar_all,radius)
            push!(clusters_info_E_other,cl_all)
            push!(clusters_info_max_E_other,maximum(cl_all))
        end
    end
    return vcat(clusters_info_E...), clusters_info_max_E, vcat(clusters_info_E_pre_post...), clusters_info_max_E_pre_post, vcat(clusters_info_E_other...), clusters_info_max_E_other
end
#_______________________________________________________________________________________________________________________

"""
function full_process_clustering_neutron_file(df::DataFrame,radius::Float64,n_Ar_info::Vector{Int64},t_n_Ar_info::Vector{<:Real})
Function to process a neutron run and return cluster information about energy and position
"""
function full_process_clustering_neutron_file(df::DataFrame,radius::Float64,n_Ar_info::Vector{Int64},t_n_Ar_info::Vector{<:Real})
    clusters_info_E = Vector{<:AbstractFloat}[]
    clusters_info_max_E = AbstractFloat[]
    clusters_info_E_bar = []
    clusters_info_E_pre_post = Vector{<:AbstractFloat}[]
    clusters_info_E_pre_post_bar = []
    clusters_info_max_E_pre_post = AbstractFloat[]
    clusters_info_E_other = Vector{<:AbstractFloat}[]
    clusters_info_E_other_bar = []
    clusters_info_max_E_other = AbstractFloat[]
    Index_evts = get_evts_index(df)
    #loop over all the events in the file
    for i in 1:1:length(Index_evts[:,1])
        i_evt = Index_evts[i,1] + 1 #since the index in geant4 starts at 0
        first = Index_evts[i,2]
        last  = Index_evts[i,3]
        data_Ar_all = @view df[first:last,:] #view to avoid copying
        #When the capture takes place in Argon
        if n_Ar_info[i_evt] == 1
            t_capture_Ar = t_n_Ar_info[i_evt]
            #n-Ar capture gammas
	    # Define the time window
            lower_bound = t_capture_Ar - 100
            upper_bound = t_capture_Ar + 100
	    # Select rows within the time window of neutron capture
            data_Ar = data_Ar_all[(data_Ar_all[:, :t] .> lower_bound) .& (data_Ar_all[:, :t] .< upper_bound), :]
            cl_all, pos_r = get_clusters_vertex_and_energy_of_evt(data_Ar,radius)
            push!(clusters_info_E,cl_all)
            push!(clusters_info_max_E,maximum(cl_all))
            push!(clusters_info_E_bar,pos_r)
            #had ellastic excitation gammas before n capture
            data_pre = data_Ar_all[data_Ar_all[:,:t] .< lower_bound,:]
            cl_all, pos_r = get_clusters_vertex_and_energy_of_evt(data_pre,radius)
            push!(clusters_info_E_pre_post,cl_all)
            push!(clusters_info_max_E_pre_post,maximum(cl_all))
            push!(clusters_info_E_pre_post_bar,pos_r)
            #n-Ar radioactivation gammas
            data_post = data_Ar_all[data_Ar_all[:,:t] .> upper_bound,:]
            cl_all, pos_r = get_clusters_vertex_and_energy_of_evt(data_post,radius)
            push!(clusters_info_E_pre_post,cl_all)
            push!(clusters_info_max_E_pre_post,maximum(cl_all))
            push!(clusters_info_E_pre_post_bar,pos_r)
        #When the capture take place elsewhere but with deposited energy in Argon
        else
            cl_all, pos_r = get_clusters_vertex_and_energy_of_evt(data_Ar_all,radius)
            push!(clusters_info_E_other,cl_all)
            push!(clusters_info_max_E_other,maximum(cl_all))
            push!(clusters_info_E_other_bar,pos_r)
        end
    end
    return clusters_info_E, clusters_info_max_E, clusters_info_E_bar, clusters_info_E_pre_post, clusters_info_max_E_pre_post, clusters_info_E_pre_post_bar, clusters_info_E_other, clusters_info_max_E_other, clusters_info_E_other_bar
end
#_______________________________________________________________________________________________________________________
"""
function full_process_clustering_file_active(df::DataFrame,radius::Float64)
function to process a full file using the dbscan algorithm, it returns the clusters of each event and the barycenters
"""
function full_process_clustering_file_active(df::DataFrame,radius::Float64)
    clusters_info_E = Vector{<:AbstractFloat}[]
    clusters_info_E_bar = []
    Index_evts = get_evts_index(df)
    #loop over all the events in the file
    for i in 1:1:length(Index_evts[:,1])
        i_evt = Index_evts[i,1] + 1 #since the index in geant4 starts at 0
        first = Index_evts[i,2]
        last  = Index_evts[i,3]
        data_Ar_evt = get_hits_in_active_LAr_TPC(df[first:last,:]) #view to avoid copying
        if size(data_Ar_evt)[1] == 0
            continue
        end
        #cluster hits
        cl_all, pos_r = get_clusters_vertex_and_energy_of_evt_space_time(data_Ar_evt,radius)
        push!(clusters_info_E,cl_all)
        push!(clusters_info_E_bar,pos_r)
    end
    return clusters_info_E, clusters_info_E_bar
end
#_______________________________________________________________________________________________________________________
"""
function Create_df_Main_Cluster_Discrimination_Emin(df_Ula::DataFrame, radius::Float64, Emin::Float64, limit::Float64)
function to create a dataframe of the main cluster if the discrimination and Emin are respected. It returns a dataframe.
"""
function Create_df_Main_Cluster_Discrimination_Emin(df_Ula::DataFrame, radius::Float64, Emin::Float64, limit::Float64)
    Liste_mainCluster = []
    Index_evts = get_evts_index(df_Ula)
    nbr_evt_rejected = 0
    t_scale = 0.1601

    for (evt_id, first, last) in eachrow(Index_evts)
        data_Ar = df_Ula[first:last, :]

        if size(data_Ar, 1) <= 3 && sum(data_Ar[:, :E]) > Emin
            push!(Liste_mainCluster, data_Ar)
            continue
        end

        coords = vcat(permutedims(Matrix(data_Ar[:, [:x, :y, :z]])),
                      permutedims(Matrix(data_Ar[:, [:t]])) * t_scale)
        clusters = dbscan(coords, radius, min_neighbors=1, min_cluster_size=1)

        data = [ [sum(data_Ar[c.core_indices, :E]) mean(data_Ar[c.core_indices, :x]) mean(data_Ar[c.core_indices, :y]) mean(data_Ar[c.core_indices, :z])] for c in clusters.clusters]
                
        data = vcat(data...)
        a_Cmax = clusters.clusters[argmax(data[:, 1])]    
        data_Cmax = data_Ar[a_Cmax.core_indices,:]

        data = data[data[:,1].> Emin,:]
        
        if isempty(data)
            continue
        end

        main_idx = argmax(data[:, 1])
        main_cluster = data[main_idx, :]

        others = data[setdiff(1:end, main_idx), :]
        too_close = any(sqrt(sum((main_cluster[2:4] .- row[2:4]).^2)) < limit for row in eachrow(others))
        
        if too_close == false
            push!(Liste_mainCluster, data_Cmax)
        end
    end
    return Liste_mainCluster
end
#_______________________________________________________________________________________________________________________
"""
function create_df_vectors_for_costheta(l, p, t, limit)
function to create a dataframe of coordinates to compute costheta. It returns a dataframe.
"""
function create_df_vectors_for_costheta(l, p, t, limit)
    df_ini  = DataFrame(l = l, p = p, t = t)
    df_sort = sort(df_ini, :t)
    df      = DataFrame(l = df_sort[:,:l] .- df_sort[1,:l], p = df_sort[:,:p] .- df_sort[1,:p])
    df_half = df
    if length(df_half[:,1]) > limit
        df_half = df_half[1:limit,:]
    end
    return df_half
end
#_______________________________________________________________________________________________________________________
"""
function Main_Cluster(clustering_evt, data_evt)
function to create a dataframe with all the deposits of the Main cluster for an event. It returns a dataframe and a float.
"""
function Main_Cluster(clustering_evt, data_evt)
    Liste_Energy = []
    for a in clustering_evt.clusters
        Sum_E = sum(data_evt[a.core_indices,:E])
        push!(Liste_Energy,Sum_E)
    end
    Eelec = maximum(Liste_Energy)
    a = clustering_evt.clusters[argmax(Liste_Energy)]    
    data_Cluster = data_evt[a.core_indices,:]
    return data_Cluster, Eelec
end
#_______________________________________________________________________________________________________________________
