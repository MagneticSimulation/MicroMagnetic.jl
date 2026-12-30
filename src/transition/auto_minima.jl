export sps_minima

function _auto_same(s,x,y)
    d=_sps_distance_metrics(x,y,s.b.active_cpu)
    d.rms<=1e-3 && d.maximum<=1e-2
end
function _auto_match(s,nodes,x,E)
    for (j,node) in enumerate(nodes)
        d=_sps_distance_metrics(x,node.spin,s.b.active_cpu)
        d.rms<=1e-3 && d.maximum<=1e-2 || continue
        # Integrated first-order force error, plus roundoff for extensive E.
        limit=max(max(1e-6,4count(s.b.active_cpu)*s.o.branch_force_tol*d.rms)*_auto_E0(s),
                  128eps()*max(abs(E),abs(node.energy)))
        abs(E-node.energy)<=limit && return j
    end
    nothing
end
function _auto_relax(s,x;tol=s.o.branch_force_tol,on_step=nothing)
    _auto_validate(s,x)
    y=x
    total=0
    for steps in (5000,10000,15000)
        y,r=_sps_native_minimize(s.b.create_sim,y,s.a.scale,s.o;tol,steps,on_step)
        total+=r.steps
        if r.converged
            E,g=_auto_force(s,y)
            _maximum_spin_norm(g)<=tol*(1+1e-8) || error("SD gradient recheck failed")
            return (;spin=y,energy=E,force=_maximum_spin_norm(g),steps=total)
        end
        r.reason==:max_steps || break
        _auto_event!(s;kind=:extend_relax,total,force=r.maximum_force)
    end
    error("Unresolved minimum after $total SD steps")
end
function _auto_displace(s,x,v,angle)
    y=similar(x)
    _geodesic_step!(y,x,v,angle/_maximum_spin_norm(v),s.b)
    y
end
function _auto_node!(s,nodes,x;origin=:seed,known=nothing)
    r=isnothing(known) ? _auto_relax(s,x) : known
    y=r.spin
    j=_auto_match(s,nodes,y,r.energy)
    !isnothing(j) && return j
    h=_auto_modes(s,y,min(4,s.o.n_modes);seed=s.o.random_seed+length(nodes))
    _certified_hessian_index(h,s.o.index_tol*_auto_E0(s))==0 ||
        error("Minimum has negative or unresolved modes")
    # Do not certify a soft or unresolved mode merely because it falls
    # between zero and the saddle-index tolerance.
    soft=findall(h.eigenvalues.-h.residuals .<= s.o.index_tol*_auto_E0(s))
    if !isempty(soft)
        h=_auto_modes(s,y,s.o.n_modes;seed=s.o.random_seed+1249,independent=true)
        _certified_hessian_index(h,s.o.index_tol*_auto_E0(s))==0 &&
            minimum(h.eigenvalues-h.residuals)>s.o.zero_mode_tol*_auto_E0(s) ||
            error("Soft minimum requires symmetry or precision review")
    end
    tests=NamedTuple[]
    for j in unique([1;soft]),sign in (-1,1)
        recovered=false
        for a in (s.o.seed_angle,0.3s.o.seed_angle)
            z=_auto_displace(s,y,view(h.eigenvectors,:,j),sign*a)
            back=_auto_relax(s,z)
            d=_sps_distance_metrics(y,back.spin,s.b.active_cpu)
            recovered=!isnothing(_auto_match(s,[r],back.spin,back.energy))
            push!(tests,(;j,angle=sign*a,d...,recovered))
            recovered && break
        end
        recovered || error("Perturbation did not return to the same minimum")
    end
    push!(nodes,(;r...,origin,values=h.eigenvalues,residuals=h.residuals,tests))
    _auto_event!(s;kind=:minimum,id=length(nodes),origin,E=r.energy)
    length(nodes)
end

function _auto_states(s,images)
    isempty(images) && throw(ArgumentError("Empty path"))
    X=images isa AbstractMatrix ? Matrix{Float64}(Array(images)) :
       reduce(hcat,[Float64.(vec(Array(z))) for z in images])
    size(X,2)>=2 || throw(ArgumentError("At least two images are needed"))
    for col in eachcol(X)
        _auto_validate(s,col)
        for i in eachindex(s.b.active_cpu)
            s.b.active_cpu[i] && continue
            j=3i-2:3i
            norm(view(col,j)-view(X,j,1))<=1e-10 ||
                throw(ArgumentError("Changed pin or nonmagnetic site in path"))
        end
    end
    X
end
_auto_resolution(s,E)=max(1e-6*_auto_E0(s),32eps()*maximum(abs,E))
function _auto_valleys(E,tol)
    ids=Int[]
    i=2
    while i<length(E)
        if E[i-1]-E[i]>tol
            j=i
            while j+1<=length(E) && abs(E[j+1]-E[i])<=tol
                j+=1
            end
            if j<length(E) && E[j+1]-E[i]>tol
                push!(ids,(i+j)÷2)
            end
            i=j
        end
        i+=1
    end
    ids
end
function _auto_extract!(s,nodes,X,E;ends=true)
    all(isfinite,E) || error("Nonfinite path energies")
    ids=_auto_valleys(E,_auto_resolution(s,E))
    todo=ends ? [1,length(E)] : Int[]
    for i in ids
        append!(todo,(i,i-1,i+1))
    end
    records=NamedTuple[]
    for i in unique(todo)
        try
            r=_auto_relax(s,X[:,i])
            id=_auto_node!(s,nodes,r.spin;known=r,origin=(:image,i-1))
            push!(records,(image=i-1,id,steps=r.steps,energy=r.energy,status=:verified))
        catch err
            _auto_numerical_error(err) || rethrow()
            push!(records,(image=i-1,id=nothing,status=:unresolved,reason=sprint(showerror,err)))
        end
        Verbose[] && @info "SPS path screening" record=last(records)
    end
    (;valleys=ids.-1,records)
end
_auto_numerical_error(e)=e isa ErrorException || e isa LinearAlgebra.LAPACKException ||
                         e isa LinearAlgebra.SingularException
"""
    sps_minima(create_sim, images)

Screen a path for intermediate minima. Images are vectors, or columns of a
3N by M matrix. The result keeps unresolved seeds separate and uses zero-based
image numbers. Energies and eigenvalues are in joules.
"""
function sps_minima(create_sim,images)
    _auto_host() do
        s=_auto_context(create_sim)
        X=_auto_states(s,images)
        E=[_transition_energy(s.b,copy(x)) for x in eachcol(X)]
        nodes=NamedTuple[]
        found=_auto_extract!(s,nodes,X,E)
        (;nodes,found...,energies=E,events=s.events,scale=s.a.scale,calls=s.calls,device_calls=s.device_calls)
    end
end
