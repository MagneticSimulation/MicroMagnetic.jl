# Numerical controls for automatic SPS. No user-supplied detection thresholds.
# All decisions use the same energy unit, even at a different minimum.
const _auto_backend_lock = ReentrantLock()
function _auto_host(run)
    lock(_auto_backend_lock) do
        backend,prec=default_backend[],Float[]
        try
            default_backend[]=CPU()
            Float[]=Float64
            run()
        finally
            Float[]=prec
            default_backend[]=backend
        end
    end
end

mutable struct _AutoSPS{B,A}
    b::B
    a::A
    o::SPSOptions
    eo::SPSEigenOptions
    gpu::Bool
    calls::Int
    device_calls::Int
    probes::Int
    events::Vector{NamedTuple}
end
function _auto_context(create)
    b=_TransitionBackend(create)
    a=energy_adapter(b.evaluator)
    b.evaluator.driver isa SD || throw(ArgumentError("Automatic SPS needs a static SD model"))
    n=count(b.active_cpu)
    k=min(2n,8)
    o=SPSOptions(energy_scale=a.scale,n_modes=k,seed_angle=0.01,maximum_step=0.03)
    eo=SPSEigenOptions(method=:lobpcg,log_every=0)
    gpu=n>=4096 && !isnothing(Base.get_extension(@__MODULE__,:CUDAExt)) &&
        _supports_affine_transition_hessian(b)
    _AutoSPS(b,a,o,eo,gpu,0,0,0,NamedTuple[])
end

function _auto_event!(s;kw...)
    event=(;kw...)
    push!(s.events,event)
    Verbose[] && @info "Automatic SPS" event
    nothing
end
_auto_E0(s)=s.a.scale.joules
_auto_cap(s)=min(2count(s.b.active_cpu),max(8,min(64,
    floor(Int,0.35Sys.free_memory()/(8*length(s.b.evaluator.spin)*30))-s.eo.block_extra)))
_auto_grow(s,k)=min(_auto_cap(s),max(k+4,ceil(Int,1.5k)))
function _auto_validate(s,x)
    _check_energy_state(s.a,x)
    length(x)==length(s.b.evaluator.spin) || throw(DimensionMismatch("SPS state"))
    x
end

# Re-evaluate every downloaded pair on the host. GPU failure or a gray
# interval always goes through the native CPU solver and its refinements.
function _auto_check_vectors(s,x,V)
    k=size(V,2)
    norm(V'*V-I,Inf)<1e-8 || error("Nonorthogonal device basis")
    E0=_auto_E0(s)
    ctx=_prepare_transition_hessian(s.b,x)
    y=similar(x)
    r=zeros(k); values=zeros(k)
    for (j,q) in enumerate(eachcol(V))
        copyto!(y,q)
        _project_tangent!(y,x,s.b)
        norm(y-q)<1e-8 || error("Device vector is outside the active tangent space")
        _apply_transition_hessian!(y,s.b,x,q,s.o.finite_difference_step,ctx)
        y ./= E0
        d=values[j]=dot(y,q)
        r[j]=norm(y-d*q)
        r[j]<=s.o.eig_atol+s.o.eig_rtol*abs(d) || error("Device HVP failed host residual check")
        for cut in (-s.o.negative_switch_tol,-s.o.index_tol,-s.o.zero_mode_tol,s.o.zero_mode_tol)
            abs(d-cut)>r[j] || error("Device residual interval intersects threshold")
        end
    end
    idx=sortperm(values)
    HessianModes(values[idx].*E0,V[:,idx],r[idx].*E0,trues(k))
end

function _auto_modes(s,x,k=s.o.n_modes;starts=nothing,seed=s.o.random_seed,independent=false)
    s.calls+=1
    k=min(2count(s.b.active_cpu),k)
    if s.gpu && !independent
        try
            ext=Base.get_extension(@__MODULE__,:CUDAExt)
            saved=default_backend[]
            V,niter=try
                default_backend[]=all_backends[1]
                ext.sps_cuda_modes(s.b.create_sim,x,s.a.scale,s.o,s.eo,k,starts,seed)
            finally
                default_backend[]=saved
            end
            m=_auto_check_vectors(s,x,V)
            s.device_calls+=1
            _auto_event!(s;kind=:gpu_ritz,iterations=niter,k)
            return m
        catch err
            err isa InterruptException && rethrow()
            s.gpu=false
            _auto_event!(s;kind=:gpu_fallback,message=sprint(showerror,err))
            @warn "SPS switched to CPU after device check" exception=err
        end
    end
    try
        return _sps_modes(s.b,x,s.a.scale,s.o;initial_modes=starts,n_modes=k,
                    seed,eigen_options=s.eo)
    catch err
        err isa InterruptException && rethrow()
        occursin("did not converge",sprint(showerror,err)) || rethrow()
        _auto_event!(s;kind=:retry_spectrum,k)
        solver=length(x)<=30000 ? SPSEigenOptions() :
            SPSEigenOptions(method=:lobpcg,maximum_iterations=800,block_extra=6,log_every=0)
        return _sps_modes(s.b,x,s.a.scale,s.o;initial_modes=starts,n_modes=k,
            seed=seed+7919,eigen_options=solver)
    end
end

function _auto_probe(s,x,q)
    s.probes+=1
    y=similar(x)
    _apply_transition_hessian!(y,s.b,x,q,s.o.finite_difference_step,
                               _prepare_transition_hessian(s.b,x))
    y ./= _auto_E0(s)
    ray=dot(y,q)
    isfinite(ray) || error("Nonfinite trial curvature")
    ray,norm(y-ray*q)
end

# Re-solve at the *same* trial point before considering a smaller step.
function _auto_track(s,x,q,h,step,edge;mix=false)
    k=length(h.eigenvalues)
    starts=h.eigenvectors
    for pass in 1:3
        m=_auto_modes(s,x,k;starts,seed=s.o.random_seed+step)
        w=m.eigenvectors'*q
        span=norm(w)
        tracked=_adaptive_track(q,m,s.o.negative_switch_tol*_auto_E0(s),SPSAdaptiveOptions())
        touches=!isnothing(tracked) && tracked.index==k
        next=_auto_grow(s,k)
        if pass<3 && next>k && (span<0.85 || (touches && edge>0))
            _auto_event!(s;kind=:expand,step,k,next,span)
            starts=m.eigenvectors
            k=next
            edge=0
            continue
        end
        if mix && span>=0.85
            # Retain the physical mixture under changes of eigenbasis.
            v=m.eigenvectors*w
            j=argmax(abs.(w))
            tracked=(;mode=normalize!(v),index=j,overlap=span,negative=false,
                     cluster_size=count(>(0.1),abs.(w)))
        end
        return m,tracked,span
    end
    error("Unexpected window state")
end

function _auto_force(s,x)
    g=similar(x)
    E=_transition_energy_gradient!(g,s.b,x)
    g ./= _auto_E0(s)
    isfinite(E) && all(isfinite,g) || error("Invalid SPS energy/gradient")
    E,g
end

# Tangent translations also provide a reproducible coordinate frame inside
# degenerate eigenspaces. They never affect certification of a Hessian index.
function _auto_translation_basis(s,x)
    mesh=s.b.evaluator.mesh
    (mesh isa CubicMesh || mesh isa FDMesh) || return nothing
    dims=(mesh.nx,mesh.ny,mesh.nz)
    prod(dims)==length(s.b.active_cpu) || return nothing
    M=reshape(x,3,dims...)
    D=zeros(length(x),3)
    for i=1:3
        dims[i]>2 || continue
        shift=ntuple(j->j==i+1 ? 1 : 0,4)
        w=view(D,:,i)
        w .= vec(circshift(M,.-shift)-circshift(M,shift))
        # Exclude wrapped boundary stencils on finite grids.
        W=reshape(w,3,dims...)
        fill!(selectdim(W,i+1,1),0.)
        fill!(selectdim(W,i+1,dims[i]),0.)
        _project_tangent!(w,x,s.b)
        n=norm(w)
        n>sqrt(eps()) ? (w ./= n) : fill!(w,0.)
    end
    D
end

function _auto_translation(s,x,v)
    D=_auto_translation_basis(s,x)
    isnothing(D) && return nothing
    p=D'*v
    (;components=abs.(p),span=sqrt(clamp(dot(p,pinv(D'*D)*p),0.,1.)))
end

# The search caches Ritz pairs only for the exact state where they were
# obtained. The last step of a speculative block must be a full refresh.
function _auto_escape(s,start,h0,seedvec;combo=false,limit=SPSAdaptiveOptions().escape_steps,
                      allow_fork=true,
                      on_step=nothing)
    x=copy(start)
    v=copy(seedvec)
    _normalize_tangent!(v,x,s.b)
    h=h0
    angle=s.o.seed_angle
    history=NamedTuple[]
    stable=edge=0
    oldlow=h.eigenvalues[1]/_auto_E0(s)
    oldray=dot(abs2.(h.eigenvectors'*v),h.eigenvalues)/_auto_E0(s)
    alert=false
    guide_arc=0.0
    fork=nothing
    while length(history)<limit
        step=length(history)+1
        mix=combo && guide_arc<0.08 && step<=8
        stride=alert || mix || stable<3 ? 1 : stable<6 ? 2 : 4
        stride=min(stride,limit-step+1)
        accepted=false
        for retry=0:SPSAdaptiveOptions().max_backtracks
            y=x; q=v; arc=0.0; last=oldray
            pending=NamedTuple[]
            for j in 1:stride
                z=similar(x); p=similar(v)
                theta=min(angle*1.25^(j-1),s.o.maximum_step)
                _geodesic_step!(z,y,q,theta/_maximum_spin_norm(q),s.b)
                rot=_maximum_spin_rotation(y,z)
                rot>10eps() || error("Automatic escape step underflow")
                _transport_tangent!(p,q,y,z,s.b)
                _normalize_tangent!(p,z,s.b)
                arc+=rot
                ray,r=_auto_probe(s,z,p)
                d=abs(ray-last)
                tol=s.o.negative_switch_tol
                guard=ray<=-tol || abs(ray+tol)<=3d || d>0.15max(abs(last),tol)
                fresh=guard || arc>=0.06-1e-12 || j==stride
                E,g=_auto_force(s,z)
                row=(step=step+j-1,energy=E,reduced_gradient=_maximum_spin_norm(g),
                     maximum_rotation=rot,rayleigh=ray,probe_residual=r,fresh,backtracks=retry)
                if !fresh
                    item=(;row...,mode_index=nothing,overlap=nothing,lowest=nothing,
                           selected=nothing,k=length(h.eigenvalues))
                    push!(pending,(;item,state=z))
                    last=ray; y=z; q=p
                    continue
                end
                m,t,span=_auto_track(s,z,p,h,row.step,edge;mix)
                if isnothing(t) || span<0.85 || (j>1 && t.overlap<0.99)
                    _auto_event!(s;kind=:rollback,step,age=j,span)
                    j==1 && (angle*=0.5)
                    stride=1
                    stable=0
                    break
                end
                low=m.eigenvalues[1]/_auto_E0(s)
                neg=low+m.residuals[1]/_auto_E0(s)<-tol
                # A transverse instability gets its own starting state,
                # without redirecting the original mode or its BB history.
                if allow_fork && neg && !t.negative && isnothing(fork)
                    fork=(;x=copy(z),h=m,v=copy(m.eigenvectors[:,1]),step=row.step)
                    _auto_event!(s;kind=:transverse,step=row.step,low,
                                 translation=_auto_translation(s,z,fork.v))
                end
                idx=t.index
                selected=m.eigenvalues[idx]/_auto_E0(s)
                item=(;row...,mode_index=idx,overlap=t.overlap,lowest=low,selected,
                      k=length(m.eigenvalues))
                push!(pending,(;item,state=z))
                for entry in pending
                    push!(history,entry.item)
                    isnothing(on_step) || on_step(entry.item,entry.state)
                end
                alert=low+tol<=3max(0.,oldlow-low)/j
                oldlow=low
                oldray=dot(abs2.(m.eigenvectors'*t.mode),m.eigenvalues)/_auto_E0(s)
                edge=idx==length(m.eigenvalues) ? edge+1 : 0
                # A well separated penultimate mode still has a reliable
                # upper neighbour. Treat a narrow or unresolved gap as an edge.
                margin=(m.eigenvalues[end]-m.eigenvalues[idx])/_auto_E0(s)
                atedge=edge>0 || (idx==length(m.eigenvalues)-1 &&
                    margin<=max(0.01abs(selected),5(m.residuals[end]+m.residuals[idx])/_auto_E0(s)))
                stable=guard || alert || t.overlap<0.99 || atedge ?
                    0 : stable+1
                angle=min(s.o.maximum_step,rot*(t.overlap>=0.99 ? 1.25 :
                          t.overlap>=sqrt(0.60) ? 1.0 : 0.5))
                guide_arc+=arc
                x=z; v=t.mode; h=m
                accepted=true
                t.negative && return (;x,h,v,history,fork,status=:negative)
                break
            end
            accepted && break
        end
        accepted || return (;x,h,v,history,fork,status=:mode_lost)
        if length(history)>=5 && sum(i.maximum_rotation for i in history[end-4:end])<0.1s.o.seed_angle
            return (;x,h,v,history,fork,status=:stalled)
        end
        # Give a distinct instability priority after a short look-ahead.
        !isnothing(fork) && length(history)>=fork.step+4 &&
            return (;x,h,v,history,fork,status=:transverse)
    end
    return (;x,h,v,history,fork,status=:budget)
end
