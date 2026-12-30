import JSON
include("provenance.jl")
export SPSResult

"""Native-relax/NEB search result. Candidates retain failed or multistep paths;
only independently verified elementary transitions enter `transitions`."""
struct SPSResult
    minimum::Vector{Float64}
    minimum_report::OptimizationReport
    modes::HessianModes
    transitions::Vector{TransitionPath}
    attempts::Vector{NamedTuple}
    candidates::Vector{NamedTuple}
    scale::EnergyScale
    options::SPSOptions
end

function _sps_native_minimize(create_sim,spin,scale,o;tol=o.branch_force_tol,steps=o.branch_steps,on_step=nothing)
    sim=create_sim()
    sim.driver isa SD || throw(ArgumentError("SPS create_sim must select driver=SD"))
    copyto!(sim.spin,spin)
    report=relax(sim;max_steps=steps,stopping_force=tol,energy_scale=scale,
                 maximum_step=o.maximum_step,save_trajectory_every=0,on_step)
    return copy(sim.spin),report
end

_sps_report_summary(r::OptimizationReport)=(converged=r.converged,reason=r.reason,
    steps=r.steps,energy_J=r.energy,maximum_force_reduced=r.maximum_force,
    maximum_rotation=r.maximum_rotation,energy_scale_J=r.scale.joules,history=r.history)

function _sps_write_json(path,value)
    temporary=path*".tmp"
    open(temporary,"w") do io
        print(io,JSON.json(value))
    end
    Base.Filesystem.rename(temporary,path)
end

function _sps_verify_minimum(backend,spin,scale,o,tol;verified_modes=nothing,eigen_options=SPSEigenOptions())
    g=zeros(length(spin));_transition_gradient!(g,backend,spin)
    _maximum_spin_norm(g)<=tol*scale.joules || return false
    modes=isnothing(verified_modes) ?
        _sps_modes(backend,spin,scale,o;n_modes=min(o.n_modes,2count(backend.active_cpu)),eigen_options) : verified_modes
    return _certified_hessian_index(modes,o.index_tol*scale.joules)==0
end

function _sps_distance_metrics(a,b,active)
    angles=[atan(norm(cross(view(a,3i-2:3i),view(b,3i-2:3i))),dot(view(a,3i-2:3i),view(b,3i-2:3i)))
            for i in eachindex(active) if active[i]]
    return (rms=norm(angles)/sqrt(length(angles)),maximum=maximum(angles))
end

# Use raw CI images. A valley is a seed for independent relaxation, never a
# classification of a metastable state. Indices match the OVF file names.
function _sps_band_diagnostics(chain,energies,coordinate,resolved)
    spacing = diff(coordinate)
    all(isfinite,spacing) && minimum(spacing)>0 ||
        error("Invalid band spacing: coincident or unordered images")
    rotations = [_maximum_spin_rotation(view(chain,:,i),view(chain,:,i+1))
                 for i in eachindex(spacing)]
    valleys = [i-1 for i in 2:length(energies)-1 if
               min(energies[i-1],energies[i+1])-energies[i] > resolved]
    return (spacing_ratio=maximum(spacing)/minimum(spacing),
            max_site_angle_rad_per_segment=rotations,valley_images_zero_based=valleys,
            energy_resolution_J=resolved)
end

function _write_sps_metadata(folder,o,scale,metadata,provenance;eigen_options=SPSEigenOptions(),adaptive=nothing)
    data=Dict("schema_version"=>3,"spirit_commit"=>"e82250d3b14411c2c2fa292d143f13e3e111ad8c",
        "policy"=>"spirit_adapted","relax_backend"=>"native_sd","path_backend"=>"native_neb",
        "tracking"=>"spirit_2N","precision"=>"Float64","backend"=>"CPU",
        "energy_scale_J"=>scale.joules,"energy_scale_source"=>scale.source,
        "options"=>Dict(string(k)=>(k==:energy_scale ? scale.joules : getproperty(o,k)) for k in fieldnames(SPSOptions)),
        "eigen_options"=>Dict(string(k)=>getfield(eigen_options,k) for k in fieldnames(SPSEigenOptions)),
        "model_metadata"=>metadata,"provenance"=>provenance,"resume_supported"=>false,
        "mmf_checkpoint_supported"=>true)
    if !isnothing(adaptive)
        data["policy"]="adaptive_geodesic_bb"
        data["tracking"]="transported_cluster"
        data["adaptive"]=Dict(string(k)=>getfield(adaptive,k) for k in fieldnames(SPSAdaptiveOptions))
    end
    temporary=joinpath(folder,"configuration.json.tmp")
    open(temporary,"w") do io
        print(io,JSON.json(data))
    end
    Base.Filesystem.rename(temporary,joinpath(folder,"configuration.json"))
end

"""
    find_transitions(create_sim, spin, options::SPSOptions;
                     mode_indices=nothing, directions=(-1,1), output_folder=nothing)

Relax the supplied state using native SD, search with Spirit's active MMF
rules, descend both saddle branches, and optimize the native energy NEB.
The original two-argument API remains available for legacy comparisons.
Final force targets and the model energy scale never loosen automatically.
"""
function find_transitions(create_sim,spin,o::SPSOptions;mode_indices=nothing,
        directions=(-1,1),output_folder=nothing,model_metadata=Dict(),on_attempt=nothing,
        n_transitions=0,branch_check_angles=(),resume_result=nothing,progress_every=25,
        checkpoint_every=25,saddle_checkpoints=Dict(),initial_modes=nothing,eigen_options=SPSEigenOptions(),
        adaptive::Union{Nothing,SPSAdaptiveOptions}=nothing)
    _validate_sps_options(o)
    _validate_eigen_options(eigen_options)
    isnothing(adaptive) || _validate_adaptive(adaptive,o)
    progress_every isa Integer && progress_every>=0 || throw(ArgumentError("progress_every must be a nonnegative integer"))
    checkpoint_every isa Integer && checkpoint_every>0 || throw(ArgumentError("checkpoint_every must be positive"))
    isnothing(resume_result) || throw(ArgumentError("Native SPS does not yet support provenance-safe resume; reuse states as fresh seeds"))
    all(d->d in (-1,1),directions) || throw(ArgumentError("directions must be +/-1"))
    all(a->isfinite(a)&&0<a<pi,branch_check_angles) || throw(ArgumentError("Invalid branch-check angles"))
    if !isnothing(output_folder)
        isdir(output_folder) && !isempty(readdir(output_folder)) && throw(ArgumentError("Use a new output directory; existing results are not overwritten"))
        mkpath(output_folder)
    end
    backend=_TransitionBackend(create_sim)
    adapter=energy_adapter(backend.evaluator;energy_scale=o.energy_scale)
    scale=adapter.scale
    _check_energy_state(adapter,spin)
    provenance=isnothing(output_folder) ? nothing : Dict("model"=>_sps_model_provenance(adapter,spin),"source"=>_sps_source_provenance())
    isnothing(provenance) || (provenance["execution"]=Dict("checkpoint_every"=>checkpoint_every,
        "initial_mode_seeds"=>isnothing(initial_modes) ? nothing : _sps_fingerprint_value(initial_modes),
        "resumed_saddles"=>Dict(string(k)=>abspath(v) for (k,v) in saddle_checkpoints)))
    isnothing(output_folder) || _write_sps_metadata(output_folder,o,scale,model_metadata,provenance;eigen_options,adaptive)
    minimize_progress=(sim,item)->begin
        if progress_every>0 && (item.step==1 || item.step%progress_every==0)
            @info "Native SPS initial relaxation" step=item.step force=item.maximum_force energy_J=item.energy
        end
    end
    minimum,minimum_report=_sps_native_minimize(create_sim,spin,scale,o;tol=o.minimum_force_tol,steps=o.minimum_steps,on_step=minimize_progress)
    if !isnothing(output_folder)
        _sps_write_json(joinpath(output_folder,"minimum_report.json"),_sps_report_summary(minimum_report))
        _save_transition_spin(create_sim,minimum,joinpath(output_folder,"minimum"))
    end
    minimum_report.converged || error("Initial native relaxation failed: $(minimum_report.reason)")
    modes=_sps_modes(backend,minimum,scale,o;initial_modes,eigen_options)
    # Reuse the freshly evaluated spectrum of this exact state. Previously
    # initial certification and seed generation repeated the same large solve.
    _sps_verify_minimum(backend,minimum,scale,o,o.minimum_force_tol;verified_modes=modes) ||
        error("Initial state has negative or unresolved low modes")
    indices=isnothing(mode_indices) ? collect(eachindex(modes.eigenvalues)) : collect(mode_indices)
    all(i->i isa Integer && 1<=i<=length(modes.eigenvalues),indices) || throw(ArgumentError("Invalid mode index"))
    !isnothing(output_folder) && begin
        _write_hessian_modes(modes,output_folder)
    end
    # Freeze an automatic scale before every subsequent fresh evaluator.
    fixed=SPSOptions(;merge(NamedTuple{fieldnames(SPSOptions)}(Tuple(getfield(o,k) for k in fieldnames(SPSOptions))),
                            (energy_scale=scale,))...)
    transitions=TransitionPath[]; attempts=NamedTuple[]; candidates=NamedTuple[]
    for mode_index in indices, direction in directions
        stage=:saddle; status=:incomplete; detail=""
        saddle=nothing; branch_reports=nothing; endpoint_spins=nothing
        ordinary=nothing; climbing=nothing; path=nothing; band_diagnostics=nothing
        folder=isnothing(output_folder) ? nothing : joinpath(output_folder,@sprintf("mode_%02d_%s",mode_index,direction>0 ? "plus" : "minus"))
        isnothing(folder) || mkpath(folder)
        try
            # Persist scalar diagnostics during MMF, including failed searches.
            # This is an audit trail, not a restartable solver checkpoint.
            progress = function (step,state,item)
                if !isnothing(folder)
                    open(joinpath(folder,"mmf_progress.jsonl"),"a") do io
                        println(io,JSON.json(item))
                    end
                end
                if progress_every>0 && (step==1 || step%progress_every==0)
                    @info "Native SPS MMF" mode_index direction step branch=item.branch force=item.reduced_gradient lowest_curvature=item.lowest_eigenvalue/scale.joules selected_curvature=item.eigenvalue/scale.joules
                end
            end
            checkpoint=isnothing(folder) ? nothing : joinpath(folder,"mmf_checkpoint.jls")
            saddle=find_saddle(create_sim,minimum,modes.eigenvectors[:,mode_index],fixed;direction,on_step=progress,
                checkpoint_file=checkpoint,checkpoint_every,
                resume_checkpoint=get(saddle_checkpoints,(mode_index,direction),nothing),eigen_options,
                adaptive,initial_modes=isnothing(adaptive) ? nothing : modes.eigenvectors)
            if !isnothing(adaptive) && !saddle.first_order && last(saddle.history).branch==:adaptive_escape
                status=:escape_exhausted
                error("No resolved negative curvature along the tracked mode in $(saddle.steps) escape steps")
            end
            saddle.first_order || error("MMF has not reached a verified first-order saddle")
            stage=:branches
            v=copy(saddle.unstable_mode);v/=_maximum_spin_norm(v)
            minus=similar(minimum);plus=similar(minimum)
            _geodesic_step!(minus,saddle.spin,v,-o.branch_angle,backend)
            _geodesic_step!(plus,saddle.spin,v,o.branch_angle,backend)
            amin,rmin=_sps_native_minimize(create_sim,minus,scale,o)
            aplus,rplus=_sps_native_minimize(create_sim,plus,scale,o)
            endpoint_spins=(amin,aplus);branch_reports=(rmin,rplus)
            rmin.converged && rplus.converged || error("Branch minimization did not converge")
            _sps_verify_minimum(backend,amin,scale,o,o.branch_force_tol;eigen_options) &&
                _sps_verify_minimum(backend,aplus,scale,o,o.branch_force_tol;eigen_options) || error("Branch endpoint has negative or uncertain low modes")
            dm=_sps_distance_metrics(minimum,amin,backend.active_cpu)
            dp=_sps_distance_metrics(minimum,aplus,backend.active_cpu)
            near,far=dm.rms<=dp.rms ? (amin,aplus) : (aplus,amin)
            distance=_sps_distance_metrics(minimum,near,backend.active_cpu)
            distance.rms<=o.minimum_match_tol && distance.maximum<=5o.minimum_match_tol || error("Neither branch matches the initial basin")
            separation=_sps_distance_metrics(amin,aplus,backend.active_cpu)
            separation.maximum>=o.distinct_minimum_tol || (status=:same_basin;error("Both branches returned to the same state"))
            for angle in branch_check_angles, sign in (-1,1)
                displaced=similar(minimum)
                _geodesic_step!(displaced,saddle.spin,v,sign*angle,backend)
                other,report=_sps_native_minimize(create_sim,displaced,scale,o)
                expected=sign<0 ? amin : aplus
                match=_sps_distance_metrics(other,expected,backend.active_cpu)
                report.converged && match.rms<=o.minimum_match_tol && match.maximum<=5o.minimum_match_tol ||
                    (status=:branch_sensitive;error("Branch endpoint depends on perturbation angle $angle"))
            end
            stage=:deduplication
            duplicate=any(transitions) do old
                a=_sps_distance_metrics(old.images[:,end],far,backend.active_cpu)
                b=_sps_distance_metrics(old.saddle.spin,saddle.spin,backend.active_cpu)
                a.rms<o.duplicate_tol && a.maximum<5o.duplicate_tol && b.rms<o.duplicate_tol && b.maximum<5o.duplicate_tol
            end
            duplicate && (status=:duplicate;error("Endpoint and saddle duplicate an accepted transition"))
            stage=:ordinary_neb
            left=div(o.images-3,2);right=o.images-3-left
            neb=NEB(create_sim(),[minimum,saddle.spin,far],[left,right];driver="SD",
                    force_units=:reduced_energy,energy_scale=scale,spring_constant=o.spring_constant,
                    name=isnothing(folder) ? "native_sps" : joinpath(folder,"neb"))
            ordinary=relax(neb;max_steps=o.neb_steps,stopping_force=o.neb_force_tol,
                           maximum_step=o.maximum_step,save_data_every=0)
            ordinary.converged || error("Ordinary NEB did not converge: $(ordinary.reason)")
            stage=:climbing_neb
            neb.clib_image=argmax(neb.energy_cpu[2:end-1])
            climbing=relax(neb;max_steps=o.ci_steps,stopping_force=o.ci_force_tol,
                           maximum_step=o.maximum_step,save_data_every=0)
            climbing.converged || error("CI NEB did not converge: $(climbing.reason)")
            stage=:path_validation
            chain=hcat(neb.image_l,reshape(neb.spin,neb.dof,neb.n_images),neb.image_r)
            ci_column=neb.clib_image+1
            refined=_sps_certify_saddle(backend,chain[:,ci_column],scale,o,saddle.steps,saddle.history;eigen_options)
            refined.first_order || error("Final CI is not a verified first-order saddle")
            energies=copy(neb.energy_cpu); peak=argmax(energies)
            peak==ci_column || error("Path highest image has moved away from the climbing image")
            energies[peak]>max(energies[1],energies[end]) || error("No positive interior barrier")
            val=_path_validation(chain,backend.active_cpu;norm_tolerance=1e-10)
            val.valid || error("Path contains invalid magnetic spins")
            coordinate=vcat(0.,cumsum(neb.distance));coordinate/=coordinate[end]
            resolved=max(1e-6*scale.joules,32eps(Float64)*maximum(abs.(energies)))
            band_diagnostics=_sps_band_diagnostics(chain,energies,coordinate,resolved)
            path=TransitionPath(chain,energies,coordinate,peak,energies[peak]-energies[1],energies[peak]-energies[end],
                 climbing.maximum_force*scale.joules,ordinary.maximum_force*scale.joules,climbing.maximum_force*scale.joules,
                 true,true,refined,mode_index,direction,true,val.zero_vector_count,val.maximum_norm_error)
            reversal=max(maximum(-diff(energies[1:peak]);init=0.),maximum(diff(energies[peak:end]);init=0.))
            if reversal>resolved
                status=:multistep_candidate;detail="Additional energy reversals require intermediate-minimum verification"
            else
                status=:accepted
                policy=isnothing(adaptive) ? "official-policy" : "adaptive"
                detail="Native SD endpoints, $policy MMF, native CI-NEB verified"
                push!(transitions,path)
            end
            isnothing(folder) || _write_transition(path,joinpath(folder,"path"),create_sim)
        catch err
            err isa InterruptException && rethrow()
            detail=sprint(showerror,err)
            if status==:incomplete
                status=occursin("spectrum_uncertain",detail) ? :spectrum_uncertain :
                       occursin("did not converge",detail) && occursin("Hessian",detail) ? :spectrum_failed :
                       get(Dict(:saddle=>:saddle_failed,:branches=>:branch_failed,
                           :ordinary_neb=>:neb_failed,:climbing_neb=>:ci_failed,
                           :path_validation=>:validation_failed),stage,:calculation_failed)
            end
        end
        candidate=(mode_index=mode_index,direction=direction,stage=stage,status=status,
                   saddle=saddle,endpoints=endpoint_spins,branch_reports=branch_reports,
                   ordinary=ordinary,climbing=climbing,path=path,band_diagnostics=band_diagnostics)
        push!(candidates,candidate)
        push!(attempts,(minimum_index=1,mode_index=mode_index,direction=direction,status=status,
                        stage=stage,detail=detail))
        if !isnothing(folder)
            _sps_write_json(joinpath(folder,"stage_reports.json"),Dict(
                "band_diagnostics"=>band_diagnostics,
                "branches"=>isnothing(branch_reports) ? nothing : map(_sps_report_summary,branch_reports),
                "ordinary_neb"=>isnothing(ordinary) ? nothing : _sps_report_summary(ordinary),
                "ci_neb"=>isnothing(climbing) ? nothing : _sps_report_summary(climbing),
                "mmf"=>isnothing(saddle) ? nothing : (first_order=saddle.first_order,
                    steps=saddle.steps,maximum_gradient_J=saddle.maximum_gradient,
                    eigenvalues_J=saddle.eigenvalues,residuals_J=saddle.residuals)))
            if !isnothing(saddle)
                _save_transition_spin(create_sim,saddle.spin,joinpath(folder,"mmf_saddle"))
                open(joinpath(folder,"mmf_history.json"),"w") do io
                    print(io,JSON.json(saddle.history))
                end
            end
            if !isnothing(endpoint_spins)
                for (i,state) in enumerate(endpoint_spins)
                    _save_transition_spin(create_sim,state,joinpath(folder,"endpoint_$i"))
                end
            end
            open(joinpath(folder,"status.json"),"w") do io
                print(io,JSON.json(attempts[end]))
            end
            _write_attempts(attempts,output_folder)
        end
        result=SPSResult(minimum,minimum_report,modes,copy(transitions),copy(attempts),copy(candidates),scale,o)
        isnothing(on_attempt) || on_attempt(result)
        n_transitions>0 && length(transitions)>=n_transitions && break
    end
    return SPSResult(minimum,minimum_report,modes,transitions,attempts,candidates,scale,o)
end

plot_transition_paths(result::SPSResult;kwargs...)=plot_transition_paths(result.transitions;kwargs...)
