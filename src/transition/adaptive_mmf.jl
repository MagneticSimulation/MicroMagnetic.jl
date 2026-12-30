export SPSAdaptiveOptions

"""Opt-in numerical policy for native SPS. Escape follows the signed, transported
mode. Once that mode has resolved negative curvature, take safeguarded BB steps
on the reflected force. Angles are maximum rotations of any active spin, in rad.
`escape_steps` includes the initial kick and is a budget, not a fixed duration."""
Base.@kwdef struct SPSAdaptiveOptions
    escape_steps::Int = 100
    minimum_overlap::Float64 = 0.60
    cluster_rtol::Float64 = 1e-3
    max_backtracks::Int = 10
    force_growth_limit::Float64 = 1.25
end

function _validate_adaptive(c::SPSAdaptiveOptions, o)
    c.escape_steps > 0 && c.max_backtracks >= 0 ||
        throw(ArgumentError("Invalid adaptive MMF budget"))
    0 < c.minimum_overlap <= o.tracking_overlap && 0 <= c.cluster_rtol < 1 ||
        throw(ArgumentError("Invalid adaptive mode tracking settings"))
    isfinite(c.force_growth_limit) && c.force_growth_limit > 1 ||
        throw(ArgumentError("Invalid reflected force growth limit"))
end

# Project the transported guide onto each nearby cluster, rather than choosing
# a column by its sign or position. Never mix across the switching threshold.
function _adaptive_track(guide, h, threshold, c)
    values, residuals = h.eigenvalues, h.residuals
    weights = h.eigenvectors' * guide
    negative(i) = values[i] + residuals[i] < -threshold
    best, score = 1:1, 0.0
    i = 1
    while i <= length(values)
        j = i
        while j < length(values) && negative(i) == negative(j+1)
            gap = values[j+1] - values[i]
            width = c.cluster_rtol * max(abs(values[i]),abs(values[j+1]))
            gap <= max(width,residuals[i]+residuals[j+1]) || break
            j += 1
        end
        projection = norm(view(weights,i:j))
        if projection > score
            best, score = i:j, projection
        end
        i = j+1
    end
    score >= c.minimum_overlap || return nothing
    index = first(best)-1 + argmax(abs.(view(weights,best)))
    mode = view(h.eigenvectors,:,best) * view(weights,best)
    normalize!(mode)
    return (;mode,index,overlap=score,cluster_size=length(best),negative=negative(index))
end

# For a root of the reflected force, use y = old_force - new_force, both
# expressed at the new state. The secant displacement is tau * transported F.
function _adaptive_bb(tau, old_force, new_force)
    y = old_force - new_force
    yy = dot(y,y)
    sy = tau * dot(old_force,y)
    estimate = sy > 0 && yy > 0 ? sy/yy : tau
    return clamp(estimate,0.25tau,1.6tau)
end

function _adaptive_saddle(backend,a,spin,mode,seed,o,c::SPSAdaptiveOptions;
        direction,on_step,checkpoint_file,checkpoint_every,resume_checkpoint,
        eigen_options,initial_modes)
    _validate_adaptive(c,o)
    scale = a.scale.joules
    identity = if !isnothing(checkpoint_file) || !isnothing(resume_checkpoint)
        base = _sps_checkpoint_identity(a,spin,Float64.(seed),o,direction;eigen_options)
        (;base,adaptive=c,initial_modes=isnothing(initial_modes) ? nothing :
            _sps_fingerprint_value(initial_modes))
    end
    history = NamedTuple[]
    angle, tau = min(o.seed_angle,o.maximum_step), o.time_step/o.mass
    modes = nothing
    if !isnothing(resume_checkpoint)
        saved = Serialization.deserialize(resume_checkpoint)
        saved.identity == identity || throw(ArgumentError("Incompatible adaptive MMF checkpoint"))
        spin,mode,modes = saved.spin,saved.mode,saved.modes
        history,angle,tau = saved.history,saved.angle,saved.tau
        _check_energy_state(a,spin)
    end
    reflecting = !isempty(history) && last(history).branch == :adaptive_reflection
    G,g,trial,guide = similar(spin),similar(spin),similar(spin),similar(spin)
    _energy_gradient!(G,g,a,spin)
    g ./= scale
    for step in length(history)+1:o.saddle_steps
        reflecting || step <= c.escape_steps || break
        if reflecting
            if _maximum_spin_norm(g) <= o.saddle_force_tol &&
                    _certified_hessian_index(modes,o.index_tol*scale)==1
                break
            end
            f = -g + 2dot(g,mode)*mode
            largest = _maximum_spin_norm(f)
            largest > 0 || break
            multiplier = min(tau,o.maximum_step/largest)
        else
            f = mode
            multiplier = angle/_maximum_spin_norm(f)
        end
        starts = isnothing(modes) ? (isnothing(initial_modes) ? reshape(mode,:,1) : initial_modes) :
                 modes.eigenvectors
        accepted = false
        reason = :step_underflow
        for retry in 0:c.max_backtracks
            dt = multiplier * 0.5^retry
            _geodesic_step!(trial,spin,f,dt,backend)
            rotation = _maximum_spin_rotation(spin,trial)
            if !(isfinite(rotation) && rotation > 0)
                reason = :step_underflow
                break
            end
            E = _energy_gradient!(G,g,a,trial)
            g ./= scale
            maxg = _maximum_spin_norm(g)
            # Reflection preserves the gradient norm. Check before doing an
            # expensive eigensolve. Energy need not decrease on either branch.
            if reflecting && norm(g) > c.force_growth_limit * norm(f)
                reason = :force_growth
                continue
            end
            h = _sps_modes(backend,trial,a.scale,o;initial_modes=starts,
                           seed=o.random_seed+step,eigen_options)
            _transport_tangent!(guide,mode,spin,trial,backend)
            _normalize_tangent!(guide,trial,backend)
            tracked = _adaptive_track(guide,h,o.negative_switch_tol*scale,c)
            if isnothing(tracked)
                reason = :mode_lost
                continue
            elseif reflecting && !tracked.negative
                reason = :lost_negative_curvature
                continue
            end
            idx = tracked.index
            if reflecting
                _transport_tangent!(guide,f,spin,trial,backend)
                next_force = -g + 2dot(g,tracked.mode)*tracked.mode
                tau = _adaptive_bb(dt,guide,next_force)
            else
                growth = tracked.overlap >= o.tracking_overlap ? 1.25 :
                         tracked.overlap >= sqrt(c.minimum_overlap) ? 1.0 : 0.5
                angle = min(o.maximum_step,rotation*growth)
            end
            mode,modes = tracked.mode,h
            spin,trial = trial,spin
            item = (step=step,energy=E,maximum_gradient=maxg*scale,reduced_gradient=maxg,
                mode_index=idx,eigenvalue=h.eigenvalues[idx],lowest_eigenvalue=h.eigenvalues[1],
                residual=h.residuals[idx],overlap=tracked.overlap,cluster_size=tracked.cluster_size,
                branch=tracked.negative ? :adaptive_reflection : :adaptive_escape,
                update=reflecting ? :reflection : :escape,maximum_rotation=rotation,
                step_size=reflecting ? dt : rotation,backtracks=retry)
            reflecting = tracked.negative
            push!(history,item)
            accepted = true
            if !isnothing(checkpoint_file) && (step%checkpoint_every==0 || step==o.saddle_steps)
                _sps_atomic_serialize(checkpoint_file,(;identity,spin,mode,modes,history,angle,tau))
            end
            isnothing(on_step) || on_step(step,copy(spin),item)
            break
        end
        accepted || error("Adaptive MMF trial failed at step $step: $reason")
    end
    return _sps_certify_saddle(backend,spin,a.scale,o,length(history),history;
        initial_modes=modes.eigenvectors,eigen_options)
end
