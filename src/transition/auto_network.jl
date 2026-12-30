export auto_sps, SPSNetwork

"""Verified minima and elementary transitions, with unresolved work kept separately."""
struct SPSNetwork
    nodes::Vector{NamedTuple}
    edges::Vector{NamedTuple}
    attempts::Vector{NamedTuple}
    events::Vector{NamedTuple}
    scale::EnergyScale
    statistics::NamedTuple
end

# Select a near-degenerate plane and another pair with a shared spatial
# footprint. Both signs of both diagonals are independent physical starts.
function _auto_seeds(h,active)
    k=length(h.eigenvalues)
    vals=h.eigenvalues
    gaps=[abs(vals[j+1]-vals[j])/max(abs(vals[j+1]),abs(vals[j]),floatmin()) for j=1:k-1]
    closest=argmin(gaps)
    mags=[vec(sqrt.(sum(abs2,reshape(v,3,:);dims=1)))[active] for v in eachcol(h.eigenvectors)]
    # Give distinct nearly degenerate planes equal opportunity. A low
    # translation doublet should not exclude an internal deformation pair.
    planes=Tuple{Int,Int}[]
    for i in sortperm(gaps)
        gaps[i]<=SPSAdaptiveOptions().cluster_rtol || break
        any(pair->i in pair || i+1 in pair,planes) && continue
        push!(planes,(i,i+1))
        length(planes)>=3 && break
    end
    isempty(planes) && push!(planes,(closest,closest+1))
    others=[i for i=1:k if !any(p->i in p,planes)]
    other=[(i,j) for i in others for j in others if j>i]
    isempty(other) || push!(planes,other[argmax([dot(mags[i],mags[j]) for (i,j) in other])])
    seeds=NamedTuple[]
    for j in 1:k
        push!(seeds,(i=j,j=0,relative=0))
        if j<=length(planes)
            a,b=planes[j]
            for rel in (1,-1)
                push!(seeds,(i=a,j=b,relative=rel))
            end
        end
    end
    seeds
end
function _auto_vector(h,seed)
    q=copy(h.eigenvectors[:,seed.i])
    if seed.j>0
        q .+= seed.relative .* view(h.eigenvectors,:,seed.j)
    end
    normalize!(q)
end

# Reinitialize BB on every fork. Full low spectra are required during
# reflection. A rejected step never updates x, g, h, v or the old force.
function _auto_reflect(s,branch)
    x=branch.x; h=branch.h; v=branch.v
    E,g=_auto_force(s,x)
    tau=s.o.time_step/s.o.mass
    hist=NamedTuple[]
    for iter=0:s.o.saddle_steps
        if _maximum_spin_norm(g)<=s.o.saddle_force_tol
            trueh=_auto_modes(s,x,length(h.eigenvalues);starts=h.eigenvectors,independent=true)
            sp=_auto_saddle(s,x,trueh,iter,hist)
            sp.first_order || error("Stationary point is not a resolved index-one saddle")
            return sp
        end
        iter==s.o.saddle_steps && break
        f=-g+2dot(g,v)*v
        dt=min(tau,s.o.maximum_step/_maximum_spin_norm(f))
        ok=false
        for retry=0:SPSAdaptiveOptions().max_backtracks
            t=dt*0.5^retry
            y=similar(x)
            _geodesic_step!(y,x,f,t,s.b)
            rot=_maximum_spin_rotation(x,y)
            isfinite(rot) && rot>0 || break
            Et,gt=_auto_force(s,y)
            norm(gt)<=SPSAdaptiveOptions().force_growth_limit*norm(g) || continue
            p=similar(v)
            _transport_tangent!(p,v,x,y,s.b)
            _normalize_tangent!(p,y,s.b)
            m,tracked,span=_auto_track(s,y,p,h,iter+1,0)
            (isnothing(tracked) || span<0.85 || !tracked.negative) && continue
            vnew=tracked.mode
            _transport_tangent!(p,f,x,y,s.b)
            tau=_adaptive_bb(t,p,-gt+2dot(gt,vnew)*vnew)
            x,h,v,g,E=y,m,vnew,gt,Et
            push!(hist,(step=iter+1,energy=E,reduced_gradient=_maximum_spin_norm(g),
                 maximum_rotation=rot,mode_index=tracked.index,overlap=tracked.overlap,backtracks=retry))
            ok=true
            break
        end
        ok || error("Reflection rejected every trial")
    end
    error("Reflection did not converge")
end

function _auto_edge!(s,nodes,edges,a,b,path)
    for e in edges
        Set((a,b))==Set((e.from,e.to)) || continue
        _auto_same(s,path.saddle.spin,e.path.saddle.spin) || continue
        abs(dot(path.saddle.unstable_mode,e.path.saddle.unstable_mode))>=0.99 || continue
        return :duplicate
    end
    ef=path.saddle.energy-nodes[a].energy
    er=path.saddle.energy-nodes[b].energy
    min(ef,er)>0 || error("Nonpositive directional barrier")
    push!(edges,(from=a,to=b,forward_barrier=ef,reverse_barrier=er,path=path))
    :verified
end

# Recursive subdivision in a single model. A visited pair prevents infinite
# splitting, but two independently located saddles can still be parallel edges.
function _auto_connect!(s,nodes,edges,a,b,X,seen)
    key=minmax(a,b)
    (a==b || key in seen) && return :cycle
    length(seen)<2s.o.images || error("Too many distinct subsegments in a single band")
    push!(seen,key)
    out=_auto_band(s,nodes,(a,b),X)
    if out.status==:verified
        return _auto_edge!(s,nodes,edges,a,b,out.path)
    elseif out.status==:split
        chain=unique([a;out.extra;b])
        unresolved=false
        for (left,right) in zip(chain,chain[2:end])
            Z=hcat(nodes[left].spin,nodes[right].spin)
            try
                status=_auto_connect!(s,nodes,edges,left,right,Z,seen)
                unresolved |= status in (:cycle,:unresolved)
                _auto_event!(s;kind=:segment,left,right,status)
            catch err
                _auto_numerical_error(err) || rethrow()
                unresolved=true
                _auto_event!(s;kind=:segment,left,right,status=:unresolved,reason=sprint(showerror,err))
            end
        end
        unresolved && return :unresolved
    end
    out.status
end
function _auto_from_saddle!(s,nodes,edges,sp)
    r=_auto_descend(s,sp)
    ids=[_auto_node!(s,nodes,z.spin;origin=:descent,known=z) for z in r]
    a,b=ids
    a!=b || error("Identical saddle endpoint nodes")
    for e in edges
        Set(ids)==Set((e.from,e.to)) && _auto_same(s,sp.spin,e.path.saddle.spin) &&
            abs(dot(sp.unstable_mode,e.path.saddle.unstable_mode))>=0.99 && return :duplicate
    end
    X=hcat(nodes[a].spin,sp.spin,nodes[b].spin)
    _auto_connect!(s,nodes,edges,a,b,X,Set{Tuple{Int,Int}}())
end

function _auto_attempt!(s,nodes,edges,attempts,id,h,seed,sign)
    q=sign*_auto_vector(h,seed)
    meta=(;id,seed,sign,k=length(h.eigenvalues))
    r=_auto_escape(s,nodes[id].spin,h,q;combo=seed.j!=0)
    push!(attempts,(;meta...,phase=:escape,status=r.status,history=r.history))
    branches=Pair{Symbol,Any}[]
    r.status==:negative && push!(branches,:tracked=>r)
    !isnothing(r.fork) && push!(branches,:transverse=>r.fork)
    for (source,branch) in branches
        try
            sp=_auto_reflect(s,branch)
            status=_auto_from_saddle!(s,nodes,edges,sp)
            push!(attempts,(;meta...,phase=source,status,steps=sp.steps,energy=sp.energy))
        catch err
            _auto_numerical_error(err) || rethrow()
            push!(attempts,(;meta...,phase=source,status=:unresolved,reason=sprint(showerror,err)))
        end
    end
    # A transverse branch may lead merely to a translated copy of the seed.
    # Resume the transported primary direction from the last *fresh* point
    # with a reset controller. Never inherit the fork's BB or its eigenvector.
    left=SPSAdaptiveOptions().escape_steps-length(r.history)
    if r.status===:transverse && left>0
        follow=_auto_escape(s,r.x,r.h,r.v;limit=left,allow_fork=false)
        push!(attempts,(;meta...,phase=:primary_continuation,status=follow.status,history=follow.history))
        if follow.status==:negative
            sp=_auto_reflect(s,follow)
            status=_auto_from_saddle!(s,nodes,edges,sp)
            push!(attempts,(;meta...,phase=:continued_saddle,status,steps=sp.steps,energy=sp.energy))
        end
    end
end
function _auto_snapshot(s,nodes,edges,attempts,remaining,started,folder)
    stats=(spectrum_calls=s.calls,gpu_calls=s.device_calls,hvp_probes=s.probes,
           elapsed_seconds=(time_ns()-started)*1e-9,pending=copy(remaining))
    net=SPSNetwork(nodes,edges,attempts,s.events,s.a.scale,stats)
    if !isnothing(folder)
        _sps_atomic_serialize(joinpath(folder,"network.jls"),net)
        _sps_write_json(joinpath(folder,"summary.json"),(;stats,
            nodes=[(;i,n.energy,n.force,n.origin,n.values,n.residuals) for (i,n) in enumerate(nodes)],
            edges=[(;e.from,e.to,e.forward_barrier,e.reverse_barrier) for e in edges],
            attempts=length(attempts),energy_unit="J"))
    end
    net
end

"""
    auto_sps(create_sim, spin; toward=nothing, output_folder=nothing, on_update=nothing)

Explore verified transitions from one magnetic state using automatic mode
selection, signed combinations, adaptive escape and image refinement. A
matrix of images may also seed a pathway. No numerical policy inputs are
required. An optional reference configuration `toward` only changes the
order of initial trials. It never constrains the path or the final state.
With CUDA loaded the eligible large eigenproblems use GPU blocks
and host residual checks. A caller can stop after a completed attempt by
returning false from on_update. Use a fresh directory for optional snapshots.
For a single-minimum search that returns both downhill trajectories without
band refinement, use `sps_saddles(create_sim, spin)`.
"""
function auto_sps(create_sim,spin;toward=nothing,output_folder=nothing,on_update=nothing)
    _auto_host() do
        if !isnothing(output_folder)
            ispath(output_folder) && throw(ArgumentError("Use a new SPS output directory"))
            mkpath(output_folder)
        end
        s=_auto_context(create_sim)
        started=time_ns()
        nodes=NamedTuple[];edges=NamedTuple[];attempts=NamedTuple[]
        band=spin isa AbstractMatrix && size(spin,1)==length(s.b.evaluator.spin) && size(spin,2)>1
        X=band ? _auto_states(s,spin) : reshape(Float64.(vec(Array(spin))),:,1)
        _auto_validate(s,view(X,:,1))
        target=isnothing(toward) ? nothing : _auto_validate(s,Float64.(vec(Array(toward))))
        if !isnothing(output_folder)
            _sps_write_json(joinpath(output_folder,"model.json"),
                (;model=_sps_model_provenance(s.a,X[:,1]),source=_sps_source_provenance(),
                  input=_sps_fingerprint_value(X),scale_J=_auto_E0(s),
                  toward=isnothing(target) ? nothing : _sps_fingerprint_value(target)))
        end
        _auto_node!(s,nodes,X[:,1])
        if band
            E=[_transition_energy(s.b,copy(x)) for x in eachcol(X)]
            found=_auto_extract!(s,nodes,X,E)
            _auto_event!(s;kind=:survey,found...)
            ordered=unique([r.id for r in sort(found.records;by=r->r.image) if !isnothing(r.id)])
            for (a,b) in zip(ordered,ordered[2:end])
                try
                    Z=length(ordered)==2 ? copy(X) : hcat(nodes[a].spin,nodes[b].spin)
                    Z[:,1]=nodes[a].spin; Z[:,end]=nodes[b].spin
                    status=_auto_connect!(s,nodes,edges,a,b,Z,Set{Tuple{Int,Int}}())
                    push!(attempts,(phase=:seed_band,a,b,status))
                catch err
                    _auto_numerical_error(err) || rethrow()
                    push!(attempts,(phase=:seed_band,a,b,status=:unresolved,reason=sprint(showerror,err)))
                end
            end
        end
        queue=[(i,0) for i in eachindex(nodes)]
        # Breadth-first discovery. Bound exploration, never soften tolerances.
        while !isempty(queue)
            id,depth=popfirst!(queue)
            if depth>=2 || id>10
                _auto_event!(s;kind=:unexpanded,id,depth)
                continue
            end
            x=nodes[id].spin
            h=_auto_modes(s,x)
            _certified_hessian_index(h,s.o.index_tol*_auto_E0(s))==0 ||
                error("Recomputed node spectrum disagrees with minimum")
            for batch=1:2
                oldedges=length(edges)
                seeds=_auto_seeds(h,s.b.active_cpu)
                if batch==2
                    seeds=filter(q->q.i>s.o.n_modes || q.j>s.o.n_modes,seeds)
                end
                tasks=[(seed,sign) for seed in seeds for sign in (-1,1)]
                if id==1 && batch==1 && !isnothing(target)
                    delta=similar(x)
                    _auto_log!(delta,x,target,s.b.active_cpu)
                    weights=h.eigenvectors'*delta
                    j=argmax(abs.(weights))
                    if abs(weights[j])>sqrt(eps())*norm(delta)
                        preferred=weights[j]>0 ? 1 : -1
                        first_trial=findfirst(t->t[1].i==j && t[1].j==0 && t[2]==preferred,tasks)
                        pushfirst!(tasks,popat!(tasks,first_trial))
                        _auto_event!(s;kind=:prioritize,mode=j,direction=preferred)
                    end
                end
                for (seed,sign) in tasks
                    before=length(nodes)
                    try
                        _auto_attempt!(s,nodes,edges,attempts,id,h,seed,sign)
                    catch err
                        _auto_numerical_error(err) || rethrow()
                        push!(attempts,(;id,seed,sign,phase=:attempt,status=:unresolved,
                            reason=sprint(showerror,err)))
                    end
                    append!(queue,[(j,depth+1) for j=before+1:length(nodes)])
                    net=_auto_snapshot(s,nodes,edges,attempts,queue,started,output_folder)
                    if !isnothing(on_update) && on_update(net)===false
                        _auto_event!(s;kind=:user_stop,id,depth)
                        return _auto_snapshot(s,nodes,edges,attempts,[(id,depth);queue],started,output_folder)
                    end
                end
                next=_auto_grow(s,length(h.eigenvalues))
                (batch==2 || length(edges)>oldedges || next<=length(h.eigenvalues)) && break
                _auto_event!(s;kind=:expand_seeds,id,next)
                h=_auto_modes(s,x,next;starts=h.eigenvectors)
                _certified_hessian_index(h,s.o.index_tol*_auto_E0(s))==0 ||
                    error("Expanded spectrum disagrees with minimum")
            end
        end
        _auto_snapshot(s,nodes,edges,attempts,queue,started,output_folder)
    end
end
