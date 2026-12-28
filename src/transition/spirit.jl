export SPSOptions

"""CPU Float64 SPS configuration. All force/curvature tolerances use the fixed
`energy_scale`; energies in returned objects remain joules. This is a scaled
adaptation of Spirit e82250d3, not bitwise reproduction of its full solver."""
Base.@kwdef struct SPSOptions
    energy_scale::Union{Symbol,Float64,EnergyScale} = :auto
    minimum_force_tol::Float64 = 1e-7
    saddle_force_tol::Float64 = 1e-6
    branch_force_tol::Float64 = 1e-7
    neb_force_tol::Float64 = 1e-5
    ci_force_tol::Float64 = 1e-6
    negative_switch_tol::Float64 = 1e-6
    zero_mode_tol::Float64 = 1e-8
    index_tol::Float64 = 1e-6
    orthogonality_tol::Float64 = 1e-8
    tracking_overlap::Float64 = 0.99
    eig_atol::Float64 = 1e-9
    eig_rtol::Float64 = 1e-6
    finite_difference_step::Float64 = 1e-4
    n_modes::Int = 10
    krylov_dimension::Int = 64
    maximum_krylov_dimension::Int = 256
    maximum_restarts::Int = 20
    seed_angle::Float64 = 0.03
    branch_angle::Float64 = 0.03
    maximum_step::Float64 = 0.05
    time_step::Float64 = 0.02
    mass::Float64 = 1.0
    minimum_steps::Int = 30000
    saddle_steps::Int = 10000
    branch_steps::Int = 30000
    neb_steps::Int = 20000
    ci_steps::Int = 20000
    images::Int = 31
    spring_constant::Float64 = 1.0
    minimum_match_tol::Float64 = 0.05
    distinct_minimum_tol::Float64 = 0.02
    duplicate_tol::Float64 = 0.05
    random_seed::Int = 314159
end

function _validate_sps_options(o::SPSOptions)
    for key in (:minimum_force_tol,:saddle_force_tol,:branch_force_tol,:neb_force_tol,
                :ci_force_tol,:negative_switch_tol,:zero_mode_tol,:index_tol,
                :orthogonality_tol,:eig_atol,:eig_rtol,:finite_difference_step,
                :seed_angle,:branch_angle,:maximum_step,:time_step,:mass,:spring_constant,
                :minimum_match_tol,:distinct_minimum_tol,:duplicate_tol)
        x=getproperty(o,key)
        isfinite(x) && x>0 || throw(ArgumentError("$key must be finite and positive"))
    end
    # The VP cap uses tan(maximum_step) before normalizing m + displacement.
    0<o.tracking_overlap<=1 && o.maximum_step<pi/2 && o.seed_angle<pi && o.branch_angle<pi || throw(ArgumentError("Invalid angular/tracking parameters"))
    o.n_modes>=2 && o.krylov_dimension>=o.n_modes && o.maximum_krylov_dimension>=o.krylov_dimension || throw(ArgumentError("Invalid mode/Krylov budget"))
    all(x->x>0,(o.minimum_steps,o.saddle_steps,o.branch_steps,o.neb_steps,o.ci_steps,o.maximum_restarts)) || throw(ArgumentError("Step budgets must be positive"))
    o.images>=5 || throw(ArgumentError("At least five images are required"))
    return o
end

# Active decision tree of Spirit Method_MMF.cpp at e82250d3. The angle uses
# the unprojected gradient, exactly as that implementation does.
function _spirit_force(G,g,v,lambda0,lambda_selected,o::SPSOptions)
    denominator=norm(v)*norm(G)
    c=denominator>0 ? abs(dot(v,G))/denominator : 0.0
    branch = if lambda0 < -o.negative_switch_tol && c > o.orthogonality_tol
        :negative_reflection
    elseif c > o.orthogonality_tol
        :convex_ascent
    elseif abs(lambda_selected)>o.zero_mode_tol
        :orthogonal_reflection
    else
        :zero_ascent
    end
    f=branch in (:negative_reflection,:orthogonal_reflection) ? -g+2dot(g,v)*v : copy(g)
    return f,branch,c
end

function _spirit_coordinates(spin,vector,active)
    coords=zeros(2count(active))
    k=0
    for i in eachindex(active)
        active[i] || continue
        m=view(spin,3i-2:3i); v=view(vector,3i-2:3i)
        x,y,z=m
        if abs(z)>1-1e-8
            a=[1.,0,0]; b=[0.,z>0 ? 1. : -1.,0]
        else
            rho=sqrt(max(0.,1-z*z))
            a=[x*z/rho,y*z/rho,-rho]; b=[-y/rho,x/rho,0.]
        end
        a-=dot(a,m)*m; a/=norm(a)
        b-=dot(b,m)*m; b/=norm(b)
        coords[2k+1]=dot(a,v); coords[2k+2]=dot(b,v)
        k+=1
    end
    return coords
end

function _spirit_tracked_mode(previous,previous_index,spin,modes,active,o)
    overlaps=[abs(dot(previous,_spirit_coordinates(spin,view(modes.eigenvectors,:,j),active))) for j in axes(modes.eigenvectors,2)]
    index=clamp(previous_index,1,length(overlaps))
    overlaps[index]<o.tracking_overlap && (index=argmax(overlaps))
    return index,overlaps
end

# Bounded adaptive work, with fixed acceptance targets. The caller receives
# failures; no failed eigensolve is converted into a zero optimization force.
function _sps_modes(backend,spin,scale,o;initial_modes=nothing,n_modes=o.n_modes,seed=o.random_seed,eigen_options=SPSEigenOptions())
    _validate_eigen_options(eigen_options)
    n=min(n_modes,2count(backend.active_cpu))
    k=max(n,o.krylov_dimension)
    atol,rtol=o.eig_atol,o.eig_rtol
    refinements=0
    failed_approximation=Ref{Any}(nothing)
    while true
        try
            modes = if eigen_options.method==:lobpcg
                _compute_hessian_modes_block(backend,spin,scale,o,eigen_options;
                    n_modes=n,initial_modes,seed,atol,rtol,
                    on_unconverged=m->(failed_approximation[]=m))
            else
                _compute_hessian_modes(backend,spin;n_modes=n,initial_modes,
                finite_difference_step=o.finite_difference_step,krylov_dimension=k,
                maximum_restarts=o.maximum_restarts,residual_tolerance=atol*scale.joules,
                relative_residual_tolerance=rtol,breakdown_tolerance=1e-12*scale.joules,
                random_seed=seed,tangent_basis=:full_2N,
                on_unconverged=m->(failed_approximation[]=m))
            end
            boundaries=scale.joules.*[-o.negative_switch_tol,-o.index_tol,-o.zero_mode_tol,o.zero_mode_tol]
            ambiguous=any(abs(modes.eigenvalues[i]-b)<=modes.residuals[i]
                          for i in eachindex(modes.eigenvalues),b in boundaries)
            if ambiguous
                refinements>=3 && error("spectrum_uncertain: residual interval crosses a fixed SPS threshold")
                refinements+=1;atol*=0.1;rtol*=0.1
                initial_modes=modes.eigenvectors
                @info "SPS refining spectrum near a decision boundary" atol=atol rtol=rtol
                continue
            end
            return modes
        catch err
            err isa InterruptException && rethrow()
            occursin("did not converge",sprint(showerror,err)) || rethrow()
            eigen_options.method==:lobpcg && rethrow()
            k>=o.maximum_krylov_dimension && rethrow()
            next=min(2k,o.maximum_krylov_dimension)
            # Reuse work only as starting vectors; convergence is rechecked.
            # Previously the enlarged solve discarded all low-mode progress.
            if !isnothing(failed_approximation[])
                initial_modes=failed_approximation[].eigenvectors
            end
            @info "SPS increasing eigensolver workspace" old_krylov=k new_krylov=next retained_seeds=(isnothing(initial_modes) ? 0 : size(initial_modes,2))
            k=next
        end
    end
end

function _sps_certify_saddle(backend,spin,scale,o,steps,history;initial_modes=nothing,eigen_options=SPSEigenOptions())
    modes=_sps_modes(backend,spin,scale,o;initial_modes,eigen_options)
    g=zeros(length(spin)); E=_transition_energy_gradient!(g,backend,spin)
    maxg=_maximum_spin_norm(g)
    index=_certified_hessian_index(modes,o.index_tol*scale.joules)
    first_order=maxg<=o.saddle_force_tol*scale.joules && index==1
    return SaddlePoint(copy(spin),E,copy(modes.eigenvectors[:,1]),modes.eigenvalues,
        modes.residuals,maxg,count(<(-o.index_tol*scale.joules),modes.eigenvalues),
        first_order,first_order,steps,history)
end

"""Spirit-source MMF with a mode kick and VP optimization. Passing
`adaptive=SPSAdaptiveOptions()` selects the separate geodesic escape/BB solver.
Both check the true physical gradient and unfiltered active-space spectrum."""
function find_saddle(create_sim,minimum_spin,initial_mode,o::SPSOptions;
                     direction=1,on_step=nothing,checkpoint_file=nothing,
                     checkpoint_every=25,resume_checkpoint=nothing,eigen_options=SPSEigenOptions(),
                     adaptive=nothing,initial_modes=nothing)
    _validate_sps_options(o)
    _validate_eigen_options(eigen_options)
    direction in (-1,1) || throw(ArgumentError("direction must be -1 or 1"))
    checkpoint_every isa Integer && checkpoint_every>0 || throw(ArgumentError("checkpoint_every must be a positive integer"))
    backend=_TransitionBackend(create_sim)
    adapter=energy_adapter(backend.evaluator;energy_scale=o.energy_scale)
    spin=Float64.(minimum_spin)
    _check_energy_state(adapter,spin)
    mode=Float64.(initial_mode)
    length(mode)==length(spin) && all(isfinite,mode) || throw(ArgumentError("Invalid SPS seed mode"))
    _normalize_tangent!(mode,spin,backend)
    mode .*= direction
    if !isnothing(adaptive)
        return _adaptive_saddle(backend,adapter,spin,mode,initial_mode,o,adaptive;
            direction,on_step,checkpoint_file,checkpoint_every,resume_checkpoint,eigen_options,initial_modes)
    end
    isnothing(initial_modes) || throw(ArgumentError("Saddle warm starts require adaptive MMF"))
    kick=mode/_maximum_spin_norm(mode)
    updated=similar(spin)
    _geodesic_step!(updated,spin,kick,o.seed_angle,backend)
    previous=_spirit_coordinates(spin,mode,backend.active_cpu)
    copyto!(spin,updated)
    previous_index=1
    starts=reshape(mode,:,1)
    velocity=zeros(length(spin)); previous_force=zeros(length(spin))
    G=zeros(length(spin)); g=zeros(length(spin))
    history=NamedTuple[]
    steps=0
    identity=isnothing(checkpoint_file) && isnothing(resume_checkpoint) ? nothing :
        _sps_checkpoint_identity(adapter,Float64.(minimum_spin),Float64.(initial_mode),o,direction;eigen_options)
    if !isnothing(resume_checkpoint)
        restored=Serialization.deserialize(resume_checkpoint)
        restored.identity==identity || throw(ArgumentError("Checkpoint source, model, seed, options or runtime differs; use the saved spin only as a fresh seed"))
        spin=copy(restored.spin);previous=copy(restored.previous);previous_index=restored.previous_index
        starts=copy(restored.starts);velocity=copy(restored.velocity);previous_force=copy(restored.previous_force)
        history=copy(restored.history);steps=restored.steps
        _check_energy_state(adapter,spin)
    end
    for step in steps+1:o.saddle_steps
        modes=_sps_modes(backend,spin,adapter.scale,o;initial_modes=starts,seed=o.random_seed+step,eigen_options)
        if step==1
            _,previous_index,_=_select_seed_mode(mode,modes)
        end
        index,overlaps=_spirit_tracked_mode(previous,previous_index,spin,modes,backend.active_cpu,o)
        mode=copy(modes.eigenvectors[:,index])
        E=_energy_gradient!(G,g,adapter,spin)
        maxg=_maximum_spin_norm(g)/adapter.scale.joules
        f,branch,c=_spirit_force(G/adapter.scale.joules,g/adapter.scale.joules,mode,
            modes.eigenvalues[1]/adapter.scale.joules,modes.eigenvalues[index]/adapter.scale.joules,o)
        item=(step=step,energy=E,maximum_gradient=maxg*adapter.scale.joules,
              reduced_gradient=maxg,mode_index=index,eigenvalue=modes.eigenvalues[index],
              lowest_eigenvalue=modes.eigenvalues[1],residual=modes.residuals[index],
              overlap=overlaps[index],mode_gradient_cosine=c,branch=branch)
        push!(history,item)
        steps=step
        isnothing(on_step) || on_step(step,copy(spin),item)
        if maxg<=o.saddle_force_tol && _certified_hessian_index(modes,o.index_tol*adapter.scale.joules)==1
            break
        end
        velocity .+= 0.5/o.mass .* (previous_force+f)
        power=dot(velocity,f); f2=dot(f,f)
        f2>0 || break
        if power<=0
            fill!(velocity,0)
        else
            velocity .= (power/f2).*f
        end
        displacement=o.time_step.*velocity + (0.5/o.mass*o.time_step).*f
        # Spirit normalizes m+displacement. Our angular cap is an explicit
        # numerical guard; do not interpret this step as physical LLG time.
        largest=_maximum_spin_norm(displacement)
        if largest>tan(o.maximum_step)
            factor=tan(o.maximum_step)/largest
            displacement .*= factor
            velocity .*= factor
        end
        updated .= spin+displacement
        for i in eachindex(backend.active_cpu)
            j=3i-2:3i
            if backend.active_cpu[i]
                @views updated[j] ./= norm(updated[j])
            else
                @views updated[j] .= spin[j]
            end
        end
        previous=_spirit_coordinates(spin,mode,backend.active_cpu)
        previous_index=index
        starts=modes.eigenvectors
        copyto!(previous_force,f)
        copyto!(spin,updated)
        if !isnothing(checkpoint_file) && (step%checkpoint_every==0 || step==o.saddle_steps)
            _sps_atomic_serialize(checkpoint_file,(identity=identity,spin=spin,previous=previous,
                previous_index=previous_index,starts=starts,velocity=velocity,
                previous_force=previous_force,history=history,steps=steps))
        end
    end
    return _sps_certify_saddle(backend,spin,adapter.scale,o,steps,history;initial_modes=starts,eigen_options)
end
