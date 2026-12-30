export sps_saddles, sps_c4_groups

# A solver may return any orthonormal basis of an exactly degenerate space.
# Project the mesh derivatives into that space and complete the basis there.
# Keep all directions, including the complement of rigid translations.
function _sps_start_basis(s, x, h)
    V = copy(h.eigenvectors)
    D = _auto_translation_basis(s, x)
    isnothing(D) && return V
    i = 1
    while i < size(V, 2)
        j = i
        while j < size(V, 2)
            gap = h.eigenvalues[j+1] - h.eigenvalues[i]
            gap <= max(s.o.eig_atol*_auto_E0(s), h.residuals[i]+h.residuals[j+1]) || break
            j += 1
        end
        if j > i
            U = V[:, i:j]
            next = i
            for q in eachcol(hcat(U*(U'*D), U))
                for k in i:next-1
                    v = view(V, :, k)
                    q .-= dot(v, q).*v
                end
                norm(q) > sqrt(eps()) || continue
                V[:, next] .= normalize!(q)
                next += 1
                next > j && break
            end
        end
        i = j+1
    end
    V
end

# Scale the orientation and spin steps by the local stiffness, in the same
# reduced units as the force. The per-site rotation bound still applies.
function _sps_hvp!(z, s, x, q, context)
    _apply_transition_hessian!(z, s.b, x, q, s.o.finite_difference_step, context)
    s.probes += 1
    z ./= _auto_E0(s)
    all(isfinite, z) || error("Nonfinite saddle-search curvature")
    z
end

function _sps_stiffness(s, x)
    q = randn(MersenneTwister(s.o.random_seed), length(x))
    _normalize_tangent!(q, x, s.b)
    z = similar(q)
    ctx = _prepare_transition_hessian(s.b, x)
    scale = 0.0
    for _ in 1:16
        _sps_hvp!(z, s, x, q, ctx)
        scale = norm(z)
        scale > 0 || error("Unresolved Hessian scale")
        q .= z ./ scale
    end
    scale
end

# Follow a signed soft mode out of the well. Rotate q towards lower curvature
# on the spin tangent space using the Rayleigh gradient Hq - (q'Hq)q.
# Once the curvature becomes negative, reverse just the force parallel to q.
# The uphill iterates are never used as a transition path.
function _sps_rotate(s, start, direction, stiffness)
    x = copy(start)
    q = copy(direction)
    _normalize_tangent!(q, x, s.b)
    z, f, y, p, g = similar(x), similar(x), similar(x), similar(x), similar(x)
    ctx = _prepare_transition_hessian(s.b, x)
    limit = 1.25 / stiffness
    switched = 0
    for i in 1:s.o.saddle_steps
        E = _transition_energy_gradient!(g, s.b, x)
        g ./= _auto_E0(s)
        isfinite(E) && all(isfinite,g) || error("Invalid saddle-search force")
        if switched != 0 && _maximum_spin_norm(g) <= s.o.saddle_force_tol
            h = _auto_modes(s, x, min(4, s.o.n_modes); independent=true,
                            seed=s.o.random_seed+271)
            sp = _auto_saddle(s, x, h, i-1, NamedTuple[])
            status = sp.first_order ? :saddle : :wrong_index
            return (; status, switched, steps=i-1, saddle=sp)
        end
        if !isnothing(ctx)
            # For an affine field its constant part and the scratch arrays
            # can be reused. Refresh the radial term at the current spin,
            # before an HVP replaces the evaluator's field.
            kernel! = _transition_euclidean_gradient_kernel!(get_backend(x), groupsize[])
            kernel!(ctx.base_gradient, s.b.evaluator.field, s.b.weights, s.b.active;
                    ndrange=length(s.b.active_cpu))
        end
        ray = 0.0
        for _ in 1:2
            _sps_hvp!(z, s, x, q, ctx)
            ray = dot(q, z)
            t = min(limit, inv(max(norm(z), eps())))
            q .-= t .* (z .- ray.*q)
            normalize!(q)
        end
        if switched == 0 && ray < -s.o.negative_switch_tol
            switched = i
        end
        parallel = dot(g, q)
        push = switched == 0 ? s.o.seed_angle/(limit*_maximum_spin_norm(q)) : parallel
        @. f = -g + (parallel + push)*q
        dt = min(limit, s.o.maximum_step / _maximum_spin_norm(f))
        _geodesic_step!(y, x, f, dt, s.b)
        _transport_tangent!(p, q, x, y, s.b)
        _normalize_tangent!(p, y, s.b)
        x, y = y, x
        q, p = p, q
    end
    (; status=switched == 0 ? :no_instability : :not_converged,
       switched, steps=s.o.saddle_steps, saddle=nothing)
end

# Both descents are energy minimizations starting next to the same saddle.
# Thin frames geometrically while keeping the exact terminal configurations.
function _sps_downhill_path!(s, nodes, edges, sp)
    any(e -> _auto_same(s, sp.spin, e.path.saddle.spin), edges) && return :duplicate
    frames = ([sp.spin], [sp.spin])
    energy = ([sp.energy], [sp.energy])
    function record(sign, x, E)
        branch = sign == -1 ? 1 : 2
        xs, es = frames[branch], energy[branch]
        if _maximum_spin_rotation(xs[end], x) >= s.o.maximum_step
            push!(xs, copy(x))
            push!(es, E)
        end
    end
    landed = _auto_descend(s, sp; on_step=record)
    src = findfirst(r -> _auto_match(s, nodes, r.spin, r.energy) == 1, landed)
    isnothing(src) && return :not_adjacent
    dst = 3 - src
    for j in 1:2
        last = landed[j]
        if _maximum_spin_rotation(frames[j][end], last.spin) > sqrt(eps())
            push!(frames[j], last.spin)
            push!(energy[j], last.energy)
        end
        tolerance = 64eps()*max(abs(sp.energy), _auto_E0(s))
        maximum(diff(energy[j]); init=0.0) <= tolerance || error("Nonmonotone descent")
        sp.energy > last.energy + tolerance || error("Unresolved barrier")
    end
    X = reduce(hcat, vcat(reverse(frames[src]), frames[dst][2:end]))
    E = vcat(reverse(energy[src]), energy[dst][2:end])
    peak = length(frames[src])
    lengths = [_sps_distance_metrics(view(X,:,j), view(X,:,j+1), s.b.active_cpu).rms
               for j in 1:size(X,2)-1]
    all(>(0), lengths) || error("Duplicate downhill images")
    arc = [0.; cumsum(lengths)]
    arc ./= arc[end]
    index = _auto_node!(s, nodes, landed[dst].spin; known=landed[dst], origin=:descent)
    index != 1 || return :same_basin
    path = (; kind=:descent, images=X, energies=E, reaction_coordinate=arc,
            saddle_index=peak, saddle=sp, forward_barrier=sp.energy-nodes[1].energy,
            reverse_barrier=sp.energy-nodes[index].energy, valid=true)
    _auto_edge!(s, nodes, edges, 1, index, path)
end

"""
    sps_saddles(create_sim, spin; output_folder=nothing, on_update=nothing)

Search from a single initial configuration. The simulation factory must
return a fresh SD model. Both signs of the low Hessian modes and their
selected combinations are explored without a target, band or endpoint.
The finite search can miss mechanisms. Inspect `net.attempts` for outcomes.

Each edge of the returned `SPSNetwork` runs from node 1 to a minimum reached
by descending from an independently checked index-one saddle. The columns of
`edge.path.images` sample both downhill trajectories, with the saddle at
`edge.path.saddle_index`. These trajectories have not been relaxed by NEB.
Energies and barriers are in joules. Symmetry-related saddles are retained.
"""
function sps_saddles(create_sim, spin; output_folder=nothing, on_update=nothing)
    _auto_host() do
        s = _auto_context(create_sim)
        started = time_ns()
        x = Float64.(vec(Array(spin)))
        _auto_validate(s, x)
        if !isnothing(output_folder)
            ispath(output_folder) && throw(ArgumentError("Use a new SPS output directory"))
            mkpath(output_folder)
            _sps_write_json(joinpath(output_folder,"model.json"),
                (; model=_sps_model_provenance(s.a,x), source=_sps_source_provenance(),
                   input=_sps_fingerprint_value(x), scale_J=_auto_E0(s), method=:sps_saddles))
        end
        nodes, edges, attempts = NamedTuple[], NamedTuple[], NamedTuple[]
        _auto_node!(s, nodes, x)
        x = nodes[1].spin
        stiffness = _sps_stiffness(s, x)
        h = _auto_modes(s, x)
        for batch in 1:2
            _certified_hessian_index(h,s.o.index_tol*_auto_E0(s)) == 0 ||
                error("Initial state is not a resolved minimum")
            V = _sps_start_basis(s, x, h)
            seeds = _auto_seeds(h, s.b.active_cpu)
            sort!(seeds; by=t -> t.j != 0)
            for seed in seeds
                batch == 2 && max(seed.i,seed.j) <= s.o.n_modes && continue
                for sign in (-1, 1)
                    meta = (; id=1, seed, sign, k=size(V,2))
                    attempt = try
                        q = sign * _auto_vector((; eigenvectors=V), seed)
                        result = _sps_rotate(s, x, q, stiffness)
                        sp = result.saddle
                        status = result.status == :saddle ?
                            _sps_downhill_path!(s, nodes, edges, sp) : result.status
                        (; meta..., status, result.steps, result.switched,
                           index=isnothing(sp) ? nothing : sp.negative_mode_count,
                           energy=isnothing(sp) ? nothing : sp.energy,
                           edge=status == :verified ? length(edges) : nothing)
                    catch err
                        _auto_numerical_error(err) || rethrow()
                        (; meta..., status=:unresolved, reason=sprint(showerror,err))
                    end
                    push!(attempts, attempt)
                    if !isnothing(on_update)
                        net = _auto_snapshot(s,nodes,edges,attempts,Tuple{Int,Int}[],started,nothing)
                        if on_update(net) === false
                            _auto_event!(s;kind=:user_stop,id=1,depth=0)
                            return _auto_snapshot(s,nodes,edges,attempts,[(1,0)],started,output_folder)
                        end
                    end
                end
            end
            next = _auto_grow(s, size(V,2))
            (batch == 2 || !isempty(edges) || next <= size(V,2)) && break
            h = _auto_modes(s, x, next; starts=V)
        end
        _auto_snapshot(s,nodes,edges,attempts,Tuple{Int,Int}[],started,output_folder)
    end
end

# Rotate both the lattice coordinates and the spin components about +z.
function _sps_quarter_turn(x, mesh)
    n = mesh.nx
    A = reshape(x, 3, n, n, mesh.nz)
    B = similar(A)
    for k in 1:mesh.nz, j in 1:n, i in 1:n
        B[1,n+1-j,i,k] = -A[2,i,j,k]
        B[2,n+1-j,i,k] =  A[1,i,j,k]
        B[3,n+1-j,i,k] =  A[3,i,j,k]
    end
    vec(B)
end

"""
    sps_c4_groups(net, mesh)

Return groups of edge indices related by in-plane quarter turns. Use this
after the search when the Hamiltonian and sample have fourfold rotational
symmetry. A square mesh alone does not establish this symmetry.

The same rotation must match the source, saddle and destination, and the
two directional barriers must agree. The original network is unchanged.
"""
function sps_c4_groups(net::SPSNetwork, mesh::Union{CubicMesh,FDMesh})
    mesh.nx == mesh.ny && mesh.dx == mesh.dy && mesh.xperiodic == mesh.yperiodic ||
        throw(ArgumentError("Fourfold symmetry requires a square in-plane mesh"))
    states(e) = (net.nodes[e.from].spin, e.path.saddle.spin, net.nodes[e.to].spin)
    function equivalent(e, f)
        tol = 1e-6 * net.scale.joules
        abs(e.forward_barrier - f.forward_barrier) <= tol || return false
        abs(e.reverse_barrier - f.reverse_barrier) <= tol || return false
        x, y = states(e), states(f)
        for turns in 0:3
            if all(maximum(abs, a .- b) <= 1e-3 for (a,b) in zip(x,y))
                return true
            end
            turns < 3 && (x = map(v -> _sps_quarter_turn(v, mesh), x))
        end
        false
    end
    groups = Vector{Int}[]
    for (i, e) in enumerate(net.edges)
        all(length(v) == 3*mesh.n_total for v in states(e)) ||
            throw(DimensionMismatch("The mesh and the SPS network have different sizes"))
        j = findfirst(g -> equivalent(e, net.edges[first(g)]), groups)
        isnothing(j) ? push!(groups, [i]) : push!(groups[j], i)
    end
    groups
end
