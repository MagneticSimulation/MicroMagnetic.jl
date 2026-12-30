# A force-driven band is not a minimization of the sum of image energies.
# Use native SD/BB updates with angular limits, never an energy Armijo test.
function _relax_native_neb!(neb;max_steps,stopping_force,maximum_step,max_backtracks,save_data_every,
                            precondition! = nothing)
    max_steps>=0 && isfinite(stopping_force) && stopping_force>0 || throw(ArgumentError("Invalid NEB budget/tolerance"))
    0<maximum_step<pi && max_backtracks>0 || throw(ArgumentError("Invalid NEB step settings"))
    driver=neb.driver
    driver.steps=0
    copyto!(driver.m_pre,neb.spin)
    effective_field(neb,neb.spin,0.0)
    maximum_force=_maximum_spin_norm(neb.field)
    old_min,old_max=driver.min_tau,driver.max_tau
    history=NamedTuple[]
    reason,steps,rotation=:max_steps,0,0.0
    try
        driver.min_tau=min(1.0,maximum_step/max(maximum_force,eps()))
        driver.max_tau=1e3
        kernel! = run_step_kernel!(get_backend(neb.spin),groupsize[])
        while steps<max_steps && maximum_force>stopping_force
            force=copy(neb.field)
            # Only precondition the trial direction. Step acceptance and
            # convergence always use the unmodified GNEB force.
            isnothing(precondition!) || precondition!(force,neb)
            compute_tau(driver,driver.m_pre,neb.spin,force,neb.n_total)
            bound=isnothing(precondition!) ? maximum_force : _maximum_spin_norm(force)
            tau=min(driver.tau,2tan(maximum_step/2)/bound)
            base=copy(neb.spin)
            isfinite(tau) && tau>0 || (reason=:step_underflow;break)
            accepted=false
            for trial in 1:max_backtracks
                copyto!(neb.spin,base)
                kernel!(driver.gk,neb.spin,force,neb.pins,tau;ndrange=neb.n_total)
                rotation=_maximum_spin_rotation(base,neb.spin)
                rotation>0 || (reason=:stalled;break)
                effective_field(neb,neb.spin,0.0)
                next_force=_maximum_spin_norm(neb.field)
                # A bounded stability guard, not a claim that NEB force must
                # decrease monotonically. Failure is reported, never accepted.
                if isfinite(next_force) && next_force<=1.5maximum_force
                    maximum_force=next_force
                    accepted=true
                    break
                end
                tau*=0.5
            end
            if !accepted
                copyto!(neb.spin,base)
                reason===:stalled || (reason=:step_underflow)
                break
            end
            copyto!(driver.m_pre,base)
            driver.tau=tau; driver.steps+=1; neb.nsteps+=1; steps+=1
            push!(history,(step=steps,maximum_force=maximum_force,maximum_rotation=rotation,step_size=tau))
            if save_data_every>0 && steps%save_data_every==0
                write_data(neb,neb.saver_energy)
                write_data(neb,neb.saver_distance)
            end
        end
    finally
        driver.min_tau=old_min;driver.max_tau=old_max
    end
    effective_field(neb,neb.spin,0.0)
    maximum_force=_maximum_spin_norm(neb.field)
    maximum_force<=stopping_force && (reason=:converged)
    if save_data_every!=0
        write_data(neb,neb.saver_energy)
        write_data(neb,neb.saver_distance)
    end
    return OptimizationReport(reason===:converged,reason,steps,maximum(neb.energy_cpu),
        maximum_force,rotation,neb.energy_adapter.scale,zeros(0,0),history)
end
