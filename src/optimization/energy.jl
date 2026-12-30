export EnergyScale, EnergyAdapter, OptimizationReport, energy_adapter, energy_gradient

"""A positive, task-fixed energy unit in joules, with its provenance."""
struct EnergyScale
    joules::Float64
    source::String
    function EnergyScale(value::Real, source::AbstractString="explicit")
        isfinite(value) && value > 0 || throw(ArgumentError("energy_scale must be finite and positive"))
        new(Float64(value), String(source))
    end
end

"""Static simulation, site weights, active spins and reference energy used by SPS."""
struct EnergyAdapter{S}
    sim::S
    weights::Vector{Float64}
    active::BitVector
    scale::EnergyScale
end

const _ConservativeEnergyInteraction = Union{
    Zeeman,Anisotropy,CubicAnisotropy,HexagonalAnisotropy,
    HeisenbergExchange,SpatialHeisenberg,HeisenbergDMI,SpatialHeisenbergDMI,
    HeisenbergCantedDMI,HeisenbergTubeBulkDMI,BiquadraticExchange,
    Exchange,DMI,
    InterlayerExchange,InterlayerDMI,Demag,DirectDemag}

"""Optimization residuals refer to the returned state. `maximum_force` is reduced."""
struct OptimizationReport
    converged::Bool
    reason::Symbol
    steps::Int
    energy::Float64
    maximum_force::Float64
    maximum_rotation::Float64
    scale::EnergyScale
    trajectory::Matrix{Float64}
    history::Vector{NamedTuple}
end

_energy_weights(sim::AtomisticSim) = Float64.(Array(sim.mu_s))
function _energy_weights(sim::MicroSim)
    sim.mesh isa FDMesh || throw(ArgumentError("Energy optimization currently supports FDMesh only"))
    return Float64.(Array(sim.mu0_Ms)) .* sim.mesh.volume
end
_energy_weights(sim::AbstractSim) = throw(ArgumentError("No verified energy adapter for $(typeof(sim))"))

function _auto_energy_scale(sim::MicroSim, weights, active)
    values = sort(Float64.(Array(sim.mu0_Ms))[active])
    mu0_ms = values[cld(length(values), 2)]
    return EnergyScale(mu0_ms^2 / mu_0 * sim.mesh.volume, "mu0*Ms_reference^2*cell_volume")
end

_energy_coefficients(x::Number) = [Float64(x)]
_energy_coefficients(x) = vec(Float64.(Array(x)))
function _auto_energy_scale(sim::AtomisticSim, weights, active)
    candidates = Float64[]
    primary_exchange = Float64[]
    for interaction in sim.interactions
        if interaction isa HeisenbergExchange
            append!(primary_exchange, abs.(_energy_coefficients(interaction.Js1)))
            for name in (:Js1, :Js2, :Js3, :Js4)
                append!(candidates, abs.(_energy_coefficients(getproperty(interaction, name))))
            end
        elseif interaction isa Anisotropy
            append!(candidates, abs.(_energy_coefficients(interaction.Ku)))
        elseif interaction isa HeisenbergDMI || interaction isa SpatialHeisenbergDMI
            append!(candidates,abs.(_energy_coefficients(interaction.Dij)))
        elseif interaction isa Zeeman
            f = transpose(hcat(Array(interaction.Hx), Array(interaction.Hy), Array(interaction.Hz)))
            append!(candidates, [weights[i]*norm(view(f,:,i)) for i in eachindex(weights) if active[i]])
        else
            throw(ArgumentError("Automatic energy scale is not registered for $(typeof(interaction)); supply energy_scale in joules"))
        end
    end
    filter!(x -> isfinite(x) && x > 0, primary_exchange)
    !isempty(primary_exchange) && return EnergyScale(maximum(primary_exchange), "max(abs(J1))")
    filter!(x -> isfinite(x) && x > 0, candidates)
    isempty(candidates) && throw(ArgumentError("No nonzero reference energy; supply energy_scale"))
    return EnergyScale(maximum(candidates), "max registered nonzero interaction coefficient")
end

"""
    energy_adapter(sim; energy_scale=:auto)

Prepare a CPU Float64 model for energy minimization and saddle-point searches.
The reference energy rescales the optimization forces. Reported energies and
barriers remain in joules. The model must have time-independent interactions.
"""
function energy_adapter(sim::AbstractSim; energy_scale=:auto)
    sim.spin isa Vector{Float64} || throw(ArgumentError("Reduced energy optimization is currently verified for CPU Float64 only"))
    weights = _energy_weights(sim)
    for interaction in sim.interactions
        if interaction isa Union{Zeeman,DMI} && interaction.ft !== _static_time
            throw(ArgumentError("SPS requires time-independent interactions"))
        end
        interaction isa _ConservativeEnergyInteraction || throw(ArgumentError("No registered static energy gradient for $(typeof(interaction)); driven/stochastic fields cannot be used for SPS"))
    end
    all(x -> isfinite(x) && x >= 0, weights) || throw(ArgumentError("Invalid magnetic weights"))
    active = BitVector((weights .> 0) .& .!Array(sim.pins))
    any(active) || throw(ArgumentError("No active magnetic directions"))
    scale = energy_scale isa EnergyScale ? energy_scale : energy_scale === :auto ?
        _auto_energy_scale(sim, weights, active) : EnergyScale(energy_scale)
    return EnergyAdapter(sim, weights, active, scale)
end

function _check_energy_state(adapter::EnergyAdapter, spin)
    length(spin) == 3length(adapter.weights) || throw(DimensionMismatch("Spin length"))
    all(isfinite, spin) || throw(ArgumentError("Nonfinite spin state"))
    for i in eachindex(adapter.weights)
        adapter.weights[i] == 0 && continue
        abs(norm(view(spin,3i-2:3i))-1) <= 1e-10 || throw(ArgumentError("Magnetic site $i is not a unit vector"))
    end
    return nothing
end

function _energy_gradient!(G, g, adapter::EnergyAdapter, spin)
    effective_field_energy(adapter.sim, spin, 0.0)
    for i in eachindex(adapter.weights)
        j = 3i-2:3i
        if adapter.active[i]
            @views G[j] .= -adapter.weights[i] .* adapter.sim.field[j]
            radial = dot(view(G,j), view(spin,j))
            @views g[j] .= G[j] .- radial .* spin[j]
        else
            G[j] .= 0
            g[j] .= 0
        end
    end
    energy = Float64(sum(adapter.sim.energy))
    isfinite(energy) && all(isfinite,g) && all(isfinite,G) || error("Nonfinite energy or gradient")
    return energy
end

"""Return joule-valued energy and gradients without changing `sim.spin`. Fields are refreshed."""
function energy_gradient(adapter::EnergyAdapter, spin=adapter.sim.spin)
    _check_energy_state(adapter, spin)
    G, g = zeros(length(spin)), zeros(length(spin))
    E = _energy_gradient!(G, g, adapter, spin)
    return (energy=E, gradient=g, euclidean_gradient=G, scale=adapter.scale)
end

function _maximum_spin_norm(v)
    largest=0.0
    @inbounds for j in 1:3:length(v)
        largest=max(largest,v[j]^2+v[j+1]^2+v[j+2]^2)
    end
    return sqrt(largest)
end
function _maximum_spin_rotation(a,b)
    largest=0.0
    @inbounds for j in 1:3:length(a)
        x=a[j+1]*b[j+2]-a[j+2]*b[j+1]
        y=a[j+2]*b[j]-a[j]*b[j+2]
        z=a[j]*b[j+1]-a[j+1]*b[j]
        d=a[j]*b[j]+a[j+1]*b[j+1]+a[j+2]*b[j+2]
        largest=max(largest,atan(sqrt(x*x+y*y+z*z),d))
    end
    return largest
end

# Reuse the native SD Cayley update and BB rule, with a separate energy force.
function _relax_energy_sd!(sim; max_steps, stopping_force, energy_scale,
                           maximum_step, save_trajectory_every, max_backtracks,on_step=nothing)
    sim.driver isa SD || throw(ArgumentError("stopping_force energy relaxation currently requires driver=SD"))
    max_steps >= 0 && isfinite(stopping_force) && stopping_force > 0 || throw(ArgumentError("Invalid convergence budget"))
    0 < maximum_step < pi && max_backtracks > 0 && save_trajectory_every >= 0 || throw(ArgumentError("Invalid step/trajectory settings"))
    adapter = energy_adapter(sim; energy_scale)
    _check_energy_state(adapter,sim.spin)
    driver = sim.driver
    driver.steps = 0
    copyto!(driver.m_pre,sim.spin)
    G, g = zeros(length(sim.spin)), zeros(length(sim.spin))
    Gtrial, gtrial = similar(G), similar(g)
    E = _energy_gradient!(G,g,adapter,sim.spin)
    force = -g ./ adapter.scale.joules
    maxforce = _maximum_spin_norm(force)
    frames = Vector{Float64}[copy(sim.spin)]
    history = NamedTuple[]
    reason, steps, rotation = :max_steps, 0, 0.0
    old_min, old_max = driver.min_tau, driver.max_tau
    try
        driver.min_tau = min(1.0, maximum_step/max(maxforce,eps()))
        driver.max_tau = 1e6
        kernel! = run_step_kernel!(get_backend(sim.spin),groupsize[])
        while steps < max_steps && maxforce > stopping_force
            compute_tau(driver,driver.m_pre,sim.spin,force,sim.n_total)
            tau = min(driver.tau, 2tan(maximum_step/2)/maxforce)
            isfinite(tau) && tau > 0 || (reason=:step_underflow; break)
            base = copy(sim.spin)
            accepted = false
            for backtrack in 0:max_backtracks-1
                copyto!(sim.spin,base)
                kernel!(driver.gk,sim.spin,force,sim.pins,tau;ndrange=sim.n_total)
                rotation = _maximum_spin_rotation(base,sim.spin)
                if rotation == 0
                    reason=:stalled
                    break
                end
                Et = _energy_gradient!(Gtrial,gtrial,adapter,sim.spin)
                allowance = 8eps(Float64)*max(abs(E),adapter.scale.joules)
                slope = dot(g,sim.spin-base)
                if Et <= E + 1e-4*slope + allowance
                    accepted=true
                    E=Et
                    copyto!(G,Gtrial); copyto!(g,gtrial)
                    break
                end
                tau *= 0.5
            end
            if !accepted
                copyto!(sim.spin,base)
                reason === :stalled || (reason=:step_underflow)
                break
            end
            copyto!(driver.m_pre,base)
            driver.tau=tau
            driver.steps+=1
            steps+=1
            force .= -g ./ adapter.scale.joules
            maxforce=_maximum_spin_norm(force)
            push!(history,(step=steps,energy=E,maximum_force=maxforce,maximum_rotation=rotation,step_size=tau))
            save_trajectory_every > 0 && steps%save_trajectory_every==0 && push!(frames,copy(sim.spin))
            isnothing(on_step) || on_step(sim,history[end])
        end
    finally
        driver.min_tau=old_min; driver.max_tau=old_max
        # Do not reuse reduced-energy BB history in a later physical-field run.
        # The actual completed step count is retained in OptimizationReport.
        driver.steps=0
    end
    E=_energy_gradient!(G,g,adapter,sim.spin)
    maxforce=_maximum_spin_norm(g)/adapter.scale.joules
    maxforce<=stopping_force && (reason=:converged)
    frames[end] == sim.spin || push!(frames,copy(sim.spin))
    return OptimizationReport(reason===:converged,reason,steps,E,maxforce,rotation,
                              adapter.scale,hcat(frames...),history)
end
