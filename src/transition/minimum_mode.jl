export SaddlePoint, find_saddle

# Geodesic minimum-mode following for spin systems follows the SPS method of
# G. P. Müller et al., Phys. Rev. Lett. 121, 197202 (2018),
# https://doi.org/10.1103/PhysRevLett.121.197202.

"""
    SaddlePoint

Result of a minimum-mode-following search. `first_order` is true only when the
final state is stationary and its checked Hessian spectrum contains exactly
one negative mode. Energy, Hessian eigenvalues, residuals, and the projected
energy gradient are stored in joules.
"""
struct SaddlePoint
    spin::Vector{Float64}
    energy::Float64
    unstable_mode::Vector{Float64}
    eigenvalues::Vector{Float64}
    residuals::Vector{Float64}
    maximum_gradient::Float64
    negative_mode_count::Int
    converged::Bool
    first_order::Bool
    steps::Int
    history::Vector{NamedTuple}
end

struct _RelaxedTransitionState
    spin::Vector{Float64}
    energy::Float64
    maximum_gradient::Float64
    maximum_dmdt::Float64
    converged::Bool
    trajectory::Matrix{Float64}
end

function _select_seed_mode(initial_mode, modes::HessianModes)
    seed = Float64.(Array(initial_mode))
    norm(seed) > 0 || error("The initial mode is zero.")
    seed ./= norm(seed)
    overlaps = [dot(seed, view(modes.eigenvectors, :, j))
                for j in axes(modes.eigenvectors, 2)]
    index = argmax(abs.(overlaps))
    mode = copy(view(modes.eigenvectors, :, index))
    overlaps[index] < 0 && (mode .*= -1)
    return mode, index, abs(overlaps[index])
end

function _track_transition_mode(previous_mode, modes, previous_spin, spin, backend)
    transported = similar(spin)
    _transport_tangent!(transported, previous_mode, previous_spin, spin, backend)
    transported ./= norm(transported)
    overlaps = Float64[]
    candidates = Any[]
    for column in axes(modes.eigenvectors, 2)
        candidate = _device_vector(view(modes.eigenvectors, :, column))
        _normalize_tangent!(candidate, spin, backend)
        push!(candidates, candidate)
        push!(overlaps, Float64(dot(transported, candidate)))
    end
    index = argmax(abs.(overlaps))
    mode = candidates[index]
    overlaps[index] < 0 && (mode .*= -1)
    return mode, index, abs(overlaps[index])
end

# Compute the MMF climbing force at a spin: the gradient with its component
# along the unstable mode inverted, ``f = -g + 2 <g, mode> mode``. This is the
# same formula used by the climbing image in GNEB and by Spirit's MMF method.
# The result is projected onto the spin tangent space and returned in a fresh
# device vector. Used by the LBFGS Atlas saddle solver below.
function _mmf_climbing_force(backend, spin, gradient, mode)
    force = similar(gradient)
    @. force = -gradient
    parallel = Float64(dot(gradient, mode))
    @. force = force + 2 * parallel * mode
    _project_tangent!(force, spin, backend)
    return force
end

# One Spirit-style LBFGS Atlas step for the MMF climbing force.
function _mmf_lbfgs_step!(state::_LBFGSAtlasState, backend, spin, gradient,
                          mode, maximum_step)
    climbing_force = _mmf_climbing_force(backend, spin, gradient, mode)
    updated = copy(spin)
    state.maxmove = Float64(maximum_step)
    step = _atlas_step!(state, backend, reshape(updated, :, 1),
                        reshape(climbing_force, :, 1);
                        energy_scale=meV, stationary=falses(1))
    return step, updated
end

function _find_saddle(backend::_TransitionBackend, minimum_spin, initial_mode;
                      direction=1, maximum_steps=4000, step_size=0.03,
                      minimum_step=1e-10, step_shrink=0.5, step_growth=1.1,
                      maximum_stagnant_steps=100,
                      gradient_tolerance=5e-27,
                      eigenvalue_tolerance=1e-28,
                      minimum_mode_overlap=0.35,
                      transverse_relaxation=0.0, mode_update_every=20,
                      log_every=20,
                      n_modes=6, finite_difference_step=2e-3,
                      krylov_dimension=max(28, n_modes + 2),
                      maximum_restarts=5, residual_tolerance=1e-28,
                      relative_residual_tolerance=5e-3,
                      breakdown_tolerance=1e-30, random_seed=314159,
                      symmetry=nothing, on_step=nothing,
                      # Solver selection for the climbing phase.
                      solver::Symbol=:lbfgs_atlas,
                      tangent_basis::Symbol=:full_2N,
                      freeze_mode::Bool=false,
                      hybrid_freeze::Bool=false,
                      hybrid_switch_threshold::Real=1e-23,
                      freeze_steps::Int=0)
    direction in (-1, 1) || error("direction must be -1 or 1.")
    # hybrid_freeze with freeze_steps: climb in freeze mode for freeze_steps
    # steps, then switch to standard MMF (recompute Hessian, follow lowest
    # mode).  This escapes the soft-mode manifold before letting MMF take
    # over to converge to the index-one saddle.
    active_freeze = freeze_mode || hybrid_freeze
    hybrid_switched = false
    maximum_steps > 0 || error("maximum_steps must be positive.")
    mode_update_every > 0 || error("mode_update_every must be positive.")
    log_every > 0 || error("log_every must be positive.")
    0 < step_shrink < 1 || error("step_shrink must be between 0 and 1.")
    step_growth >= 1 || error("step_growth must be at least 1.")
    _check_solver_symbol(solver)
    solver in (:lbfgs_atlas, :fire) ||
        error("MMF solver must be :lbfgs_atlas or :fire.")
    effective_solver = solver

    spin = _device_vector(minimum_spin)
    if !isnothing(symmetry)
        source = copy(spin)
        _project_transition_spin!(spin, source, symmetry, backend)
    end
    previous_spin = copy(spin)
    previous_mode = nothing
    previous_modes = nothing
    selected_mode = _device_vector(initial_mode)
    selected_eigenvalues = Float64[]
    selected_residuals = Float64[]
    history = NamedTuple[]
    converged = false
    maximum_gradient = Inf
    cached_modes = nothing
    cached_index = 0
    force_mode_refresh = false
    best_negative_gradient = Inf
    best_negative_spin = copy(spin)
    best_negative_mode = copy(selected_mode)
    last_negative_improvement = 0
    completed_steps = 0
    fire_velocity = create_zeros(length(spin))
    fire_time_step = step_size
    fire_alpha = 0.1
    fire_positive_steps = 0
    climbing_solver_state = Ref{_TransitionSolverState}()
    climbing_solver_initialized = false
    maximum_fire_step = max(step_size, 0.05)

    for step in 1:maximum_steps
        # Switch from freeze to standard MMF after freeze_steps steps.
        if hybrid_freeze && !hybrid_switched && freeze_steps > 0 &&
           step > freeze_steps
            active_freeze = false
            hybrid_switched = true
            force_mode_refresh = true
            previous_mode = nothing
            previous_modes = nothing
            fill!(fire_velocity, 0)
            fire_time_step = step_size
            fire_alpha = 0.1
            fire_positive_steps = 0
            if climbing_solver_initialized
                _reset_solver_state!(climbing_solver_state[])
            end
            @info "Hybrid freeze: switching to standard MMF after freeze" step=step freeze_steps=freeze_steps energy=_transition_energy(backend, spin)
        end
        do_refresh = force_mode_refresh || step == 1 ||
                     (step - 1) % mode_update_every == 0
        refresh_mode = !active_freeze && do_refresh
        mode, index, overlap, modes = if active_freeze
            # Frozen mode: transport the initial mode along the path and
            # evaluate the Rayleigh quotient without a full Hessian solve.
            if isnothing(previous_mode)
                transported = _device_vector(initial_mode)
            else
                transported = similar(previous_mode)
                _transport_tangent!(
                    transported, previous_mode, previous_spin, spin, backend)
            end
            _normalize_tangent!(transported, spin, backend)
            hessian_ctx = _prepare_transition_hessian(backend, spin)
            hv = create_zeros(length(spin))
            _apply_constrained_transition_hessian!(
                hv, backend, spin, transported, finite_difference_step,
                hessian_ctx, symmetry)
            rq = Float64(dot(transported, hv))
            rq_residual = Float64(norm(hv .- rq .* transported))
            dummy = HessianModes(
                [rq], reshape(Array(transported), :, 1),
                [rq_residual], BitVector([false]))
            cached_modes = dummy
            cached_index = 1
            force_mode_refresh = false
            (transported, 1, 1.0, dummy)
        elseif refresh_mode
            starts = isnothing(previous_modes) ? initial_mode : previous_modes
            refreshed = _compute_hessian_modes(
                backend, spin; n_modes=n_modes, initial_modes=starts,
                finite_difference_step=finite_difference_step,
                krylov_dimension=krylov_dimension,
                maximum_restarts=maximum_restarts,
                residual_tolerance=residual_tolerance,
                relative_residual_tolerance=relative_residual_tolerance,
                breakdown_tolerance=breakdown_tolerance,
                random_seed=random_seed + step - 1,
                symmetry=symmetry,
                tangent_basis=tangent_basis)
            refreshed_mode, refreshed_index, refreshed_overlap =
                if isnothing(previous_mode)
                    host_mode, host_index, host_overlap =
                        _select_seed_mode(initial_mode, refreshed)
                    (_device_vector(host_mode), host_index, host_overlap)
                else
                    _track_transition_mode(
                        previous_mode, refreshed, previous_spin, spin, backend)
                end
            cached_modes = refreshed
            cached_index = refreshed_index
            force_mode_refresh = false
            (refreshed_mode, refreshed_index, refreshed_overlap, refreshed)
        else
            transported = similar(previous_mode)
            _transport_tangent!(
                transported, previous_mode, previous_spin, spin, backend)
            _normalize_tangent!(transported, spin, backend)
            (transported, cached_index, 1.0, cached_modes)
        end
        selected_mode = mode
        if refresh_mode && climbing_solver_initialized &&
           effective_solver === :lbfgs_atlas
            _reset_solver_state!(climbing_solver_state[])
        end
        selected_eigenvalues = modes.eigenvalues
        selected_residuals = modes.residuals
        eigenvalue = modes.eigenvalues[index]

        gradient = create_zeros(length(spin))
        energy = _transition_energy_gradient!(gradient, backend, spin)
        if !isnothing(symmetry)
            source = copy(gradient)
            _project_transition_vector!(
                gradient, source, spin, symmetry, backend)
        end
        maximum_gradient = _maximum_site_norm(gradient, backend)
        completed_steps = step

        if eigenvalue < -eigenvalue_tolerance
            if maximum_gradient < best_negative_gradient
                best_negative_gradient = maximum_gradient
                last_negative_improvement = step
                copyto!(best_negative_spin, spin)
                best_negative_mode = copy(mode)
            elseif step - last_negative_improvement >= maximum_stagnant_steps
                copyto!(spin, best_negative_spin)
                copyto!(previous_spin, best_negative_spin)
                previous_mode = copy(best_negative_mode)
                previous_modes = nothing
                fill!(fire_velocity, 0)
                fire_time_step = max(minimum_step,
                                     fire_time_step * step_shrink)
                fire_alpha = 0.1
                fire_positive_steps = 0
                last_negative_improvement = step
                force_mode_refresh = true
                # Reset the climbing solver as well so stale history does not
                # pull the search back toward the stagnated iterate.
                if climbing_solver_initialized
                    _reset_solver_state!(climbing_solver_state[])
                end
                maximum_fire_step = max(minimum_step,
                                         maximum_fire_step * step_shrink)
                continue
            end
        else
            best_negative_gradient = Inf
            last_negative_improvement = step
        end

        if eigenvalue < -eigenvalue_tolerance && maximum_gradient <= gradient_tolerance &&
           (!refresh_mode || active_freeze)
            active_freeze = false
            force_mode_refresh = true
            previous_mode = copy(mode)
            copyto!(previous_spin, spin)
            continue
        end
        converged = !active_freeze && refresh_mode && modes.converged[index] &&
                    eigenvalue < -eigenvalue_tolerance && maximum_gradient <= gradient_tolerance
        update_step = 0.0
        search_direction = create_zeros(length(spin))
        updated = similar(spin)
        if !converged
            force = -gradient
            if eigenvalue >= -eigenvalue_tolerance
                # Positive-eigenvalue region: push away from the minimum along
                # the selected mode. This phase is MMF-specific and always
                # uses the legacy steepest-ascent + transverse-SD strategy.
                fill!(fire_velocity, 0)
                fire_time_step = step_size
                fire_alpha = 0.1
                fire_positive_steps = 0
                search_direction .= direction .* mode
                transverse_force = force .- dot(force, mode) .* mode
                transverse_scale = _maximum_site_norm(transverse_force, backend)
                transverse_scale > 0 &&
                    (search_direction .+= transverse_relaxation .*
                                          transverse_force ./ transverse_scale)
                _project_tangent!(search_direction, spin, backend)
                direction_scale =
                    _scale_by_maximum_site!(search_direction, backend)
                direction_scale > 0 ||
                    error("Saddle search direction vanished at step $step.")
                update_step = overlap < minimum_mode_overlap ?
                              0.5 * step_size : step_size
                _geodesic_step!(updated, spin, search_direction, update_step,
                                backend)
            else
                # Negative-eigenvalue (climbing) region: dispatch to the
                # requested solver. The legacy :fire path is unchanged.
                if effective_solver === :lbfgs_atlas
                    if !climbing_solver_initialized
                        climbing_solver_state[] = _atlas_state(
                            backend, reshape(spin, :, 1);
                            memory=3, maxmove=maximum_fire_step)
                        climbing_solver_initialized = true
                    end
                    update_step, updated = _mmf_lbfgs_step!(
                        climbing_solver_state[], backend, spin, gradient,
                        mode, maximum_fire_step)
                else
                    # MicroMagnetic FIRE extension.
                    search_direction .= force .- 2 * dot(force, mode) .* mode
                    _project_tangent!(search_direction, spin, backend)
                    search_direction ./= meV
                    fire_velocity .+= fire_time_step .* search_direction
                    power = Float64(dot(fire_velocity, search_direction))
                    speed = Float64(norm(fire_velocity))
                    force_norm = Float64(norm(search_direction))
                    if power > 0
                        if speed > 0 && force_norm > 0
                            @. fire_velocity =
                                (1 - fire_alpha) * fire_velocity +
                                fire_alpha * speed / force_norm * search_direction
                        end
                        fire_positive_steps += 1
                        if fire_positive_steps > 5
                            fire_time_step =
                                min(0.5, fire_time_step * step_growth)
                            fire_alpha *= 0.99
                        end
                    else
                        fill!(fire_velocity, 0)
                        fire_time_step =
                            max(minimum_step, fire_time_step * step_shrink)
                        fire_alpha = 0.1
                        fire_positive_steps = 0
                    end
                    copyto!(search_direction, fire_velocity)
                    direction_scale =
                        _maximum_site_norm(search_direction, backend)
                    if direction_scale > 0
                        update_step = min(
                            fire_time_step * direction_scale, maximum_fire_step)
                        search_direction ./= direction_scale
                        overlap < minimum_mode_overlap &&
                            (update_step *= 0.5)
                        _geodesic_step!(updated, spin, search_direction,
                                        update_step, backend)
                    else
                        update_step = 0.0
                        copyto!(updated, spin)
                    end
                end
            end
        else
            copyto!(updated, spin)
        end

        item = (step=step, energy=energy, eigenvalue=eigenvalue,
                maximum_gradient=maximum_gradient, mode_overlap=overlap,
                eigen_residual=modes.residuals[index], step_size=update_step)
        push!(history, item)
        if step == 1 || step % log_every == 0 || converged
            @info "Saddle search progress" step energy eigenvalue maximum_gradient overlap update_step solver=effective_solver
        end
        isnothing(on_step) || on_step(step, Array(spin), item)
        converged && break

        copyto!(previous_spin, spin)
        previous_mode = copy(mode)
        previous_modes = copy(modes.eigenvectors)
        if !isnothing(symmetry)
            source = copy(updated)
            _project_transition_spin!(
                updated, source, symmetry, backend)
        end
        eigenvalue < -eigenvalue_tolerance && effective_solver === :fire &&
            _transport_tangent!(
                fire_velocity, fire_velocity, spin, updated, backend)
        copyto!(spin, updated)
    end

    validation_modes = _compute_hessian_modes(
        backend, spin; n_modes=max(2, n_modes),
        initial_modes=Array(selected_mode),
        finite_difference_step=finite_difference_step,
        krylov_dimension=max(krylov_dimension, max(2, n_modes) + 2),
        maximum_restarts=maximum_restarts,
        residual_tolerance=residual_tolerance,
        relative_residual_tolerance=relative_residual_tolerance,
        breakdown_tolerance=breakdown_tolerance,
        random_seed=random_seed + maximum_steps,
        symmetry=nothing,
        tangent_basis=tangent_basis)
    gradient = create_zeros(length(spin))
    _transition_gradient!(gradient, backend, spin)
    maximum_gradient = _maximum_site_norm(gradient, backend)
    negative_count = count(<(-eigenvalue_tolerance), validation_modes.eigenvalues)
    stationary = maximum_gradient <= gradient_tolerance
    first_order = stationary && _certified_hessian_index(validation_modes, eigenvalue_tolerance) == 1
    unstable_index = argmin(validation_modes.eigenvalues)
    converged = first_order
    return SaddlePoint(
        Float64.(Array(spin)), _transition_energy(backend, spin),
        copy(validation_modes.eigenvectors[:, unstable_index]), validation_modes.eigenvalues,
        validation_modes.residuals, maximum_gradient, negative_count,
        converged, first_order, completed_steps, history)
end

"""
    find_saddle(create_sim, minimum_spin, mode; direction=1, ...)

Follow one Hessian mode away from a minimum and then invert the force component
along the tracked minimum mode until a first-order saddle is reached.

# Arguments

## Required
- `create_sim`: a zero-argument function that returns a fresh, equivalent
  simulation.
- `minimum_spin`: the relaxed minimum spin configuration (3N-element vector)
  from which the search starts.
- `mode`: the initial Hessian eigenvector to follow. The search displaces the
  spin along this mode and then climbs against the inverted force component.

## Search direction
- `direction::Int=1`: direction to follow the mode. `1` follows the mode
  forward (positive displacement), `-1` follows it backward.

## Climbing phase
- `maximum_steps::Int=4000`: maximum number of MMF steps.
- `step_size::Real=0.03`: initial step size for the FIRE-like relaxation
  during the climbing phase. Adjusted dynamically.
- `minimum_step::Real=1e-10`: minimum allowed step size. If the step shrinks
  below this, the search stops.
- `step_shrink::Real=0.5`: factor by which the step size is reduced when the
  force is not aligned with the velocity.
- `step_growth::Real=1.1`: factor by which the step size grows when the
  force and velocity are aligned.
- `maximum_stagnant_steps::Int=100`: maximum consecutive steps without
  energy improvement before the search is considered stalled.
- `gradient_tolerance::Real=5e-27`: maximum site-norm gradient (in joules)
  for the saddle to be considered stationary.
- `eigenvalue_tolerance::Real=1e-28`: threshold (in joules) below which
  eigenvalues are considered non-negative. Used to count negative modes.
- `minimum_mode_overlap::Real=0.35`: minimum overlap between the tracked mode
  and the lowest Hessian mode. If the overlap drops below this, the mode is
  re-selected.
- `transverse_relaxation::Real=0.0`: fraction of the gradient component
  orthogonal to the mode that is relaxed away before force inversion.
  0.0 disables this feature.
- `mode_update_every::Int=20`: recompute the Hessian modes every N steps.
  Lower values give more accurate mode tracking at higher cost.
- `log_every::Int=20`: log progress every N steps.

## Hessian solve (passed to `compute_hessian_modes` during mode updates)
- `n_modes::Int=6`: number of lowest eigenpairs to compute.
- `finite_difference_step::Real=2e-3`: angular spin displacement for the
  finite-difference Hessian-vector product.
- `krylov_dimension::Int=max(28, n_modes + 2)`: Krylov subspace size.
- `maximum_restarts::Int=5`: maximum Lanczos restarts.
- `residual_tolerance::Real=1e-28`: absolute residual tolerance, in joules.
- `relative_residual_tolerance::Real=5e-3`: dimensionless relative residual
  tolerance.
- `breakdown_tolerance::Real=1e-30`: Lanczos breakdown threshold.
- `random_seed::Int=314159`: random seed for reproducibility.
- `symmetry=nothing`: optional discrete symmetry for subspace projection.
- `on_step=nothing`: optional callback function called after each MMF step.

## Solver
- `solver::Symbol=:lbfgs_atlas`: solver for the climbing phase.
  Currently only `:lbfgs_atlas` is supported (Spirit-style LBFGS Atlas).
- `tangent_basis::Symbol=:full_2N`: tangent-space basis for the Hessian
  solve. See `compute_hessian_modes` for details.

## Freeze mode
- `freeze_mode::Bool=false`: if `true`, freeze the initial mode direction
  throughout the search without recomputing the Hessian. The Rayleigh
  quotient is evaluated along the transported mode at each step.
- `hybrid_freeze::Bool=false`: if `true`, use freeze mode for the first
  `freeze_steps` steps, then switch to standard MMF (recompute Hessian,
  follow the lowest mode). This helps escape the soft-mode manifold before
  letting MMF converge to the index-one saddle.
- `freeze_steps::Int=0`: number of freeze-mode steps before switching to
  standard MMF when `hybrid_freeze=true`. Must be positive to enable
  hybrid freeze.
- `hybrid_switch_threshold::Real=1e-23`: (reserved) energy threshold for
  the hybrid freeze switch. Currently unused.

This is the systematic saddle-point search (SPS) method introduced by G. P.
Müller et al., *Phys. Rev. Lett.* **121**, 197202 (2018),
https://doi.org/10.1103/PhysRevLett.121.197202. The geodesic minimum-mode
following implementation also follows the scalable formulation discussed by
H. Schrautzer et al., *Phys. Rev. B* **112**, 104433 (2025),
https://doi.org/10.1103/z673-hhnp.
"""
function find_saddle(create_sim, minimum_spin, mode; kwargs...)
    return _find_saddle(_TransitionBackend(create_sim), minimum_spin, mode; kwargs...)
end

"""
    relax_transition(create_sim, spin; gradient_tolerance=5e-27, ...)

Energy-scaled Riemannian L-BFGS minimization for SPS endpoints. The Hamiltonian
and magnetic moments are unchanged. Convergence uses the true maximum active
site energy gradient (J); zero displacement is never accepted on its own.
`maximum_dmdt` is retained as an optimizer displacement diagnostic, not a
physical time derivative. Legacy stopping_dmdt/using_time_factor keywords are
accepted for compatibility but do not determine convergence.
"""
function relax_transition(create_sim, spin; kwargs...)
    _relax_transition_state(_TransitionBackend(create_sim), spin; kwargs...)
end
export relax_transition

function _relax_transition_state(backend::_TransitionBackend, initial_spin;
        maximum_steps=20_000, stopping_dmdt=1e-3, using_time_factor=true,
        gradient_tolerance=5e-27, energy_scale=meV, maximum_step=0.1,
        maximum_trajectory_frames=400, memory=8)
    maximum_steps > 0 && gradient_tolerance > 0 && energy_scale > 0 ||
        error("Invalid minimization budget, tolerance, or energy scale")
    maximum_trajectory_frames >= 2 && maximum_step > 0 || error("Invalid trajectory settings")
    spin = _device_vector(initial_spin)
    _path_validation(reshape(spin, :, 1), backend.active_cpu).valid ||
        error("Invalid minimum/branch input spins")
    gradient = create_zeros(length(spin))
    energy = _transition_energy_gradient!(gradient, backend, spin)
    gradient ./= energy_scale
    displacements, differences = Any[], Any[]
    frames = [Float64.(Array(spin))]
    stride = max(1, cld(maximum_steps, maximum_trajectory_frames - 1))
    maximum_change = 0.0
    for step in 1:maximum_steps
        _maximum_site_norm(gradient, backend) * energy_scale <= gradient_tolerance && break
        q = copy(gradient)
        alpha = zeros(length(displacements))
        rho = [inv(Float64(dot(y, s))) for (s,y) in zip(displacements,differences)]
        for k in reverse(eachindex(displacements))
            alpha[k] = rho[k] * Float64(dot(displacements[k], q))
            q .-= alpha[k] .* differences[k]
        end
        gamma = isempty(displacements) ? 1.0 :
            Float64(dot(displacements[end], differences[end]) / dot(differences[end],differences[end]))
        direction = gamma .* q
        for k in eachindex(displacements)
            beta = rho[k] * Float64(dot(differences[k],direction))
            direction .+= (alpha[k]-beta) .* displacements[k]
        end
        direction .*= -1
        _project_tangent!(direction, spin, backend)
        slope = Float64(dot(gradient,direction))
        if !(isfinite(slope) && slope < 0)
            empty!(displacements);empty!(differences)
            direction .= -gradient
            slope = -Float64(dot(gradient,gradient))
        end
        scale = _maximum_site_norm(direction,backend)
        step_size = min(1.0, maximum_step / scale)
        trial = similar(spin);trial_gradient = similar(gradient)
        trial_energy = energy
        accepted = false
        for backtrack in 1:40
            _geodesic_step!(trial,spin,direction,step_size,backend)
            trial_energy = _transition_energy_gradient!(trial_gradient,backend,trial)
            trial_gradient ./= energy_scale
            roundoff = 8eps(Float64) * max(abs(energy / energy_scale), 1.0)
            if (trial_energy-energy)/energy_scale <= 1e-4 * step_size*slope + roundoff
                accepted = true;break
            end
            step_size *= 0.5
        end
        accepted || break
        maximum_change = Float64(maximum(abs.(trial .- spin)))
        maximum_change > 0 || break
        old_gradient = similar(gradient)
        _transport_tangent!(old_gradient,gradient,spin,trial,backend)
        new_s = similar(direction)
        _transport_tangent!(new_s,direction,spin,trial,backend)
        new_s .*= step_size
        new_y = trial_gradient .- old_gradient
        for vectors in (displacements,differences), k in eachindex(vectors)
            transported = similar(vectors[k])
            _transport_tangent!(transported,vectors[k],spin,trial,backend)
            vectors[k] = transported
        end
        sy = Float64(dot(new_s,new_y))
        if sy > 1e-12 * norm(new_s)*norm(new_y)
            push!(displacements,new_s);push!(differences,new_y)
            length(displacements) > memory && (popfirst!(displacements);popfirst!(differences))
        else
            empty!(displacements);empty!(differences)
        end
        copyto!(spin,trial);copyto!(gradient,trial_gradient);energy=trial_energy
        step % stride == 0 && push!(frames,Float64.(Array(spin)))
    end
    final_gradient = create_zeros(length(spin))
    energy = _transition_energy_gradient!(final_gradient,backend,spin)
    maximum_gradient = Float64(_maximum_site_norm(final_gradient,backend))
    result = Float64.(Array(spin))
    frames[end] == result || push!(frames,result)
    return _RelaxedTransitionState(result, energy, maximum_gradient,
        maximum_change, maximum_gradient <= gradient_tolerance, hcat(frames...))
end

function _relax_saddle_branches(backend::_TransitionBackend, saddle::SaddlePoint;
                                perturbation=0.03, maximum_steps=20_000,
                                stopping_dmdt=1e-3, using_time_factor=true,
                                gradient_tolerance=5e-27)
    spin = _device_vector(saddle.spin)
    mode = _device_vector(saddle.unstable_mode)
    _normalize_tangent!(mode, spin, backend)
    _scale_by_maximum_site!(mode, backend)
    minus_spin, plus_spin = similar(spin), similar(spin)
    _geodesic_step!(minus_spin, spin, mode, -perturbation, backend)
    _geodesic_step!(plus_spin, spin, mode, perturbation, backend)
    minus_state = _relax_transition_state(
        backend, minus_spin; maximum_steps=maximum_steps,
        stopping_dmdt=stopping_dmdt, using_time_factor=using_time_factor,
        gradient_tolerance=gradient_tolerance)
    plus_state = _relax_transition_state(
        backend, plus_spin; maximum_steps=maximum_steps,
        stopping_dmdt=stopping_dmdt, using_time_factor=using_time_factor,
        gradient_tolerance=gradient_tolerance)
    return minus_state, plus_state
end
