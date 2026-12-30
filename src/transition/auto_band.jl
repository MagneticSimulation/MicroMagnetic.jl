export sps_refine_band, sps_redistribute

function _auto_clean(s,X)
    keep=[1]
    for j=2:size(X,2)
        d=_maximum_spin_rotation(view(X,:,last(keep)),view(X,:,j))
        if d>sqrt(eps())
            push!(keep,j)
        elseif j==size(X,2)
            keep[end]=j
        end
    end
    length(keep)>=2 || throw(ArgumentError("All images coincide"))
    X[:,keep]
end
function _auto_insert(s,X,counts)
    M=size(X,2)
    length(counts)==M-1 || throw(DimensionMismatch())
    Y=similar(X,size(X,1),M+sum(counts))
    col=1
    for j=1:M-1
        a=view(X,:,j);b=view(X,:,j+1)
        Y[:,col]=a
        for n=1:counts[j]
            col+=1
            Y[:,col]=_safe_interpolate_device(s.b,a,b,n/(counts[j]+1))
        end
        col+=1
    end
    Y[:,end]=X[:,end]
    _auto_states(s,Y)
end
function _auto_spacing(s,X)
    d=Float64[];theta=Float64[]
    for j=1:size(X,2)-1
        m=_sps_distance_metrics(view(X,:,j),view(X,:,j+1),s.b.active_cpu)
        push!(d,m.rms)
        push!(theta,m.maximum)
    end
    median=sort(d)[cld(length(d),2)]
    median>0 || error("Degenerate path spacing")
    d./median,theta
end

# A tangent at one image is a vector of spherical logarithms, not a
# difference of the three Cartesian components at two different bases.
function _auto_log!(q,x,y,active)
    fill!(q,0.)
    for i in eachindex(active)
        active[i] || continue
        j=3i-2:3i
        @views begin
            c=clamp(dot(x[j],y[j]),-1.,1.)
            q[j].=y[j].-c.*x[j]
            r=norm(q[j])
            r>1e-13 && (q[j].*=atan(r,c)/r)
        end
    end
    q
end
function _auto_mesh(s,X,E;previous=Int[],geometry_only=false)
    M=size(X,2)
    spacing,angles=_auto_spacing(s,X)
    score=max.(spacing./1.5,angles./0.15)
    bends=Int[]
    if !geometry_only
        u=zeros(size(X,1));v=similar(u)
        span=maximum(E)-minimum(E)
        noise=_auto_resolution(s,E)
        for j=2:M-1
            _auto_log!(u,view(X,:,j),view(X,:,j-1),s.b.active_cpu)
            _auto_log!(v,view(X,:,j),view(X,:,j+1),s.b.active_cpu)
            cosine=-dot(u,v)/max(norm(u)*norm(v),eps())
            if cosine<cosd(25)
                push!(bends,j)
                if j in previous
                    seg=spacing[j]>spacing[j-1] ? j : j-1
                    score[seg]=max(score[seg],1.1)
                end
            end
        end
        for j=1:M-1
            # Evaluate a true spherical midpoint near a peak or large gap.
            nearpeak=(j>1 && E[j]>=max(E[j-1],E[j+1])) ||
                     (j+1<M && E[j+1]>=max(E[j],E[j+2]))
            nearpeak || score[j]>0.85 || continue
            mid=_safe_interpolate_device(s.b,view(X,:,j),view(X,:,j+1),0.5)
            diff=abs(_transition_energy(s.b,mid)-(E[j]+E[j+1])/2)
            localE=view(E,max(1,j-3):min(M,j+4))
            resolution=max(5noise,0.02max(maximum(localE)-minimum(localE),0.05span))
            score[j]=max(score[j],diff/resolution)
        end
    end
    counts=zeros(Int,M-1)
    room=min(max(1,floor(Int,0.15M)),max(0,121-M))
    for j in sortperm(score;rev=true)
        score[j]>1 && room>0 || break
        counts[j]=1
        room-=1
    end
    (;counts,bends,spacing,angles,score)
end
"""
    sps_redistribute(create_sim, images)

Repair duplicate images and insert spherical midpoints at unusually large
gaps. This single geometric pass does not estimate a barrier.
"""
function sps_redistribute(create_sim,images)
    _auto_host() do
        s=_auto_context(create_sim)
        X=_auto_clean(s,_auto_states(s,images))
        m=_auto_mesh(s,X,nothing;geometry_only=true)
        Y=_auto_insert(s,X,m.counts)
        (;images=Y,counts=m.counts,before=_auto_spacing(s,X),after=_auto_spacing(s,Y))
    end
end
function _auto_build(s,X)
    b=NEB(s.b.create_sim(),[copy(x) for x in eachcol(X)],zeros(Int,size(X,2)-1);
          driver="SD",force_units=:reduced_energy,energy_scale=s.a.scale,
          spring_constant=s.o.spring_constant,clib_image=-1)
    effective_field(b,b.spin,0.)
    b
end
_auto_chain(b)=hcat(b.image_l,reshape(b.spin,b.dof,b.n_images),b.image_r)
function _auto_initial_band(s,X)
    Z=_auto_clean(s,X)
    gaps=size(Z,2)-1
    n=max(0,s.o.images-gaps-1)
    counts=fill(div(n,gaps),gaps)
    counts[1:rem(n,gaps)].+=1
    _auto_insert(s,Z,counts)
end

function _auto_saddle(s,x,h,steps,history)
    E,g=_auto_force(s,x)
    f=_maximum_spin_norm(g)
    index=_certified_hessian_index(h,s.o.index_tol*_auto_E0(s))
    ok=f<=s.o.saddle_force_tol && index==1
    SaddlePoint(copy(x),E,copy(h.eigenvectors[:,1]),h.eigenvalues,h.residuals,
        f*_auto_E0(s),count(<(-s.o.index_tol*_auto_E0(s)),h.eigenvalues),ok,ok,steps,history)
end
function _auto_descend(s,sp;on_step=nothing)
    ends=NamedTuple[]
    for sign in (-1,1)
        start=_auto_displace(s,sp.spin,sp.unstable_mode,sign*s.o.branch_angle)
        callback=isnothing(on_step) ? nothing : (sim,row)->on_step(sign,sim.spin,row.energy)
        isnothing(on_step) || on_step(sign,start,_transition_energy(s.b,start))
        ref=_auto_relax(s,start;on_step=callback)
        for theta in (s.o.seed_angle,2s.o.branch_angle)
            other=_auto_relax(s,_auto_displace(s,sp.spin,sp.unstable_mode,sign*theta))
            !isnothing(_auto_match(s,[ref],other.spin,other.energy)) ||
                error("Descending branch changes basin with perturbation angle")
        end
        push!(ends,ref)
    end
    _auto_same(s,ends[1].spin,ends[2].spin) && error("Both descents return to one basin")
    ends
end
function _auto_valley_check(s,nodes,X,E,ends)
    found=_auto_extract!(s,nodes,X,E;ends=false)
    isempty(found.valleys) && return nothing
    extra=unique([r.id for r in sort(found.records;by=r->r.image)
                  if !isnothing(r.id) && !(r.id in ends)])
    _auto_event!(s;kind=:valleys,found...,extra)
    !isempty(extra) && return (;status=:split,extra,found)
    any(r->isnothing(r.id),found.records) && return (;status=:unresolved,extra,found)
    nothing
end
function _auto_band(s,nodes,ends,X)
    o=s.o
    X=_auto_initial_band(s,X)
    b=_auto_build(s,X)
    bends=Int[]
    total=0
    rounds=0
    block=50
    ordinary=nothing
    ready=false
    while total<o.neb_steps
        rounds+=1
        ordinary=relax(b;max_steps=min(block,o.neb_steps-total),stopping_force=o.neb_force_tol,
                       maximum_step=o.maximum_step,save_data_every=0)
        total+=ordinary.steps
        X=_auto_chain(b)
        E=copy(b.energy_cpu)
        _auto_event!(s;kind=:band,rounds,total,images=length(E),force=ordinary.maximum_force)
        if ordinary.converged || ordinary.reason!=:max_steps || rounds==2
            candidate=_auto_valley_check(s,nodes,X,E,ends)
            isnothing(candidate) || return candidate
        end
        ordinary.converged || ordinary.reason==:max_steps || error("GNEB stalled")
        m=_auto_mesh(s,X,E;previous=bends)
        if sum(m.counts)>0
            _auto_event!(s;kind=:insert,segments=findall(>(0),m.counts),rounds)
            X=_auto_insert(s,X,m.counts)
            b=_auto_build(s,X)
            empty!(bends)
            block=50
            continue
        end
        if ordinary.converged
            maximum(m.score)<=1 || error("GNEB image budget exhausted")
            if isempty(setdiff(m.bends,bends))
                ready=true
                break
            end
        end
        bends=m.bends
        block=min(500,2block)
    end
    ready || error("Ordinary GNEB did not converge")
    b.clib_image=argmax(b.energy_cpu[2:end-1])
    ci=relax(b;max_steps=o.ci_steps,stopping_force=o.ci_force_tol,
             maximum_step=o.maximum_step,save_data_every=0)
    _auto_finish_band(s,nodes,ends,b,ordinary,ci,total)
end

# Apply the same independent CI, spectrum and basin checks to a preconditioned
# band. Always inspect the original GNEB force, not the optimizer's direction.
function _auto_finish_band(s,nodes,ends,b,ordinary,ci,total)
    o=s.o
    ordinary.converged && ordinary.maximum_force<=o.neb_force_tol ||
        error("Ordinary GNEB did not converge")
    effective_field(b,b.spin,0.)
    _maximum_spin_norm(b.field)<=o.ci_force_tol || error("Final CI force recheck failed")
    Y=_auto_chain(b); E=copy(b.energy_cpu)
    candidate=_auto_valley_check(s,nodes,Y,E,ends)
    isnothing(candidate) || return candidate
    ci.converged || error("Climbing image did not converge")
    p=b.clib_image+1
    tol=_auto_resolution(s,E)
    p==argmax(E) && E[p]>max(E[1],E[end])+tol || error("No resolved interior CI peak")
    min(minimum(diff(E[1:p])),minimum(-diff(E[p:end])))>=-tol ||
        error("Extra energy reversals on final band")
    val=_path_validation(Y,s.b.active_cpu;norm_tolerance=1e-10)
    val.valid && all(>(0),b.distance) || error("Invalid final GNEB geometry")
    x=Y[:,p]
    h=_auto_modes(s,x;independent=true,seed=o.random_seed+271)
    sp=_auto_saddle(s,x,h,ci.steps,NamedTuple[])
    sp.first_order || error("Final CI stationary point has not passed index one")
    landed=_auto_descend(s,sp)
    ids=[_auto_match(s,nodes,z.spin,z.energy) for z in landed]
    Set(ids)==Set(ends) || error("CI descents disagree with proposed endpoints")
    coord=[0.;cumsum(b.distance)]
    coord./=coord[end]
    path=TransitionPath(Y,E,coord,p,E[p]-E[1],E[p]-E[end],ci.maximum_force*_auto_E0(s),
              ordinary.maximum_force*_auto_E0(s),ci.maximum_force*_auto_E0(s),true,true,
              sp,0,0,true,val.zero_vector_count,val.maximum_norm_error)
    (;status=:verified,path,ends,total,ci_steps=ci.steps)
end
"""Optimize a supplied band, splitting out newly verified minima before reporting any barrier."""
function sps_refine_band(create_sim,images)
    _auto_host() do
        s=_auto_context(create_sim)
        X=_auto_states(s,images)
        nodes=NamedTuple[]
        ends=(_auto_node!(s,nodes,X[:,1]),_auto_node!(s,nodes,X[:,end]))
        ends[1]!=ends[2] || error("Band endpoints match")
        X[:,1]=nodes[ends[1]].spin
        X[:,end]=nodes[ends[2]].spin
        result=_auto_band(s,nodes,ends,X)
        (;result...,nodes,events=s.events,scale=s.a.scale)
    end
end
