export SPSEigenOptions

"""Numerical eigensolver settings, separate from fixed SPS acceptance tolerances.
`:lanczos` preserves the baseline; `:lobpcg` uses block Rayleigh-Ritz iteration.
The exchange preconditioner changes the linear solve, never the physical HVP."""
Base.@kwdef struct SPSEigenOptions
    method::Symbol=:lanczos
    preconditioner::Symbol=:auto
    block_extra::Int=4
    maximum_iterations::Int=400
    regularization::Float64=1e-8
    log_every::Int=10
end

function _validate_eigen_options(c::SPSEigenOptions)
    c.method in (:lanczos,:lobpcg) || throw(ArgumentError("Unknown eigensolver"))
    c.preconditioner in (:auto,:none,:exchange) || throw(ArgumentError("Unknown preconditioner"))
    c.block_extra>=0 && c.maximum_iterations>0 && c.log_every>=0 || throw(ArgumentError("Invalid block eigensolver budget"))
    isfinite(c.regularization) && c.regularization>0 || throw(ArgumentError("Invalid preconditioner regularization"))
    c
end

function _constant_exchange_coefficient(values)
    a=Array(values)
    isempty(a) && return 0.0
    all(==(a[1]),a) || return nothing
    Float64(a[1])
end

function _sps_exchange_symbol(sim::AtomisticSim,scale)
    sim.mesh isa CubicMesh || return nothing
    coefficients=zeros(4);found=false
    for interaction in sim.interactions
        interaction isa SpatialHeisenberg && return nothing
        interaction isa HeisenbergExchange || continue
        for (i,key) in enumerate((:Js1,:Js2,:Js3,:Js4))
            value=_constant_exchange_coefficient(getfield(interaction,key))
            isnothing(value) && return nothing
            coefficients[i]+=value/scale.joules
        end
        found=true
    end
    found ? (kind=:atomistic,coefficients=coefficients) : nothing
end

function _sps_exchange_symbol(sim::MicroSim,scale)
    sim.mesh isa FDMesh || return nothing
    coefficients=zeros(3);found=false
    for interaction in sim.interactions
        interaction isa Exchange || continue
        for (i,key) in enumerate((:Ax,:Ay,:Az))
            spacing=(sim.mesh.dx,sim.mesh.dy,sim.mesh.dz)[i]
            value = _constant_exchange_coefficient(getfield(interaction, key))
            isnothing(value) && return nothing
            coefficients[i] += 2value*sim.mesh.volume/(scale.joules*spacing^2)
        end
        found=true
    end
    found ? (kind=:micromagnetic,coefficients=coefficients) : nothing
end
_sps_exchange_symbol(sim,scale)=nothing

struct _SPSDSTPreconditioner{P}
    ranges::NTuple{3,UnitRange{Int}}
    dimensions::NTuple{3,Int}
    denominator::Array{Float64,3}
    work::Array{Float64,5}
    plan::P
    normalization::Float64
end

function _sps_preconditioner(backend,scale,columns,c; symbol_only=false)
    c.preconditioner==:none && return nothing
    sim=backend.evaluator;symbol=_sps_exchange_symbol(sim,scale)
    if isnothing(symbol)
        c.preconditioner==:exchange && throw(ArgumentError("No registered uniform exchange preconditioner for this model"))
        return nothing
    end
    dimensions=(Int(sim.mesh.nx),Int(sim.mesh.ny),Int(sim.mesh.nz))
    mask=reshape(backend.active_cpu,dimensions)
    locations=findall(mask)
    ranges=ntuple(d->minimum(i[d] for i in locations):maximum(i[d] for i in locations),3)
    if prod(length.(ranges))!=length(locations)
        c.preconditioner==:exchange && throw(ArgumentError("Exchange DST preconditioner needs a rectangular active domain"))
        return nothing
    end
    sizes=length.(ranges)
    denominator=zeros(sizes)
    cosines=ntuple(d->cos.(pi.*(1:sizes[d])./(sizes[d]+1)),3)
    for z in 1:sizes[3],y in 1:sizes[2],x in 1:sizes[1]
        cs=(cosines[1][x],cosines[2][y],cosines[3][z])
        value=0.0
        if symbol.kind==:atomistic
            J1,J2,J3,J4=symbol.coefficients
            for d in 1:3
                dimensions[d]>1 && (value+=2J1*(1-cs[d]))
                dimensions[d]>2 && (value+=2J4*(1-(2cs[d]^2-1)))
            end
            for (a,b) in ((1,2),(1,3),(2,3))
                dimensions[a]>1 && dimensions[b]>1 && (value+=4J2*(1-cs[a]*cs[b]))
            end
            all(>(1),dimensions) && (value+=8J3*(1-prod(cs)))
        else
            for d in 1:3
                dimensions[d]>1 && (value+=2symbol.coefficients[d]*(1-cs[d]))
            end
        end
        denominator[x,y,z]=value
    end
    # This positive regularization belongs solely to M, not the Hessian.
    floor=c.regularization*max(maximum(abs,denominator),1.0)
    denominator .= max.(abs.(denominator),floor)
    symbol_only && return (;ranges,dimensions,denominator)
    work=zeros(sizes...,3,columns)
    plan=FFTW.plan_r2r!(work,FFTW.RODFT00,(1,2,3);flags=FFTW.ESTIMATE)
    return _SPSDSTPreconditioner(ranges,dimensions,denominator,work,plan,
        Float64(prod(2 .* (sizes .+ 1))))
end

function _sps_precondition!(output,residual,preconditioner,spin,backend)
    if isnothing(preconditioner)
        copyto!(output,residual)
    else
        p=preconditioner;columns=size(residual,2)
        source=reshape(residual,3,p.dimensions...,columns)
        target=reshape(output,3,p.dimensions...,columns)
        for k in 1:columns,component in 1:3
            @views p.work[:,:,:,component,k] .= source[component,p.ranges...,k]
        end
        p.plan*p.work
        p.work ./= reshape(p.denominator,size(p.denominator)...,1,1)
        p.plan*p.work
        fill!(output,0.0)
        for k in 1:columns,component in 1:3
            @views target[component,p.ranges...,k] .= p.work[:,:,:,component,k]./p.normalization
        end
    end
    for k in axes(output,2)
        _project_tangent!(view(output,:,k),spin,backend)
    end
    return output
end

function _compute_hessian_modes_block(backend,spin,scale,o,c;
        n_modes=o.n_modes,initial_modes=nothing,seed=o.random_seed,
        atol=o.eig_atol,rtol=o.eig_rtol,on_unconverged=nothing)
    _validate_eigen_options(c)
    spin isa Vector{Float64} || throw(ArgumentError("Block eigensolver currently requires CPU Float64"))
    n=length(spin);count_modes=min(n_modes,2count(backend.active_cpu))
    block=min(count_modes+c.block_extra,2count(backend.active_cpu))
    rng=MersenneTwister(seed)
    context=_prepare_transition_hessian(backend,spin)
    preconditioner=_sps_preconditioner(backend,scale,block,c)
    X=zeros(n,block);AX=similar(X);q=zeros(n);aq=zeros(n)
    function apply!(out,v)
        _apply_constrained_transition_hessian!(out,backend,spin,v,o.finite_difference_step,context,nothing)
        out ./= scale.joules
        out
    end
    for j in 1:block
        if initial_modes isa AbstractMatrix && j<=size(initial_modes,2)
            copyto!(q,view(initial_modes,:,j))
        elseif initial_modes isa AbstractVector && j==1
            copyto!(q,initial_modes)
        else
            randn!(rng,q)
        end
        _project_tangent!(q,spin,backend);_orthogonalize_columns!(q,X,j-1)
        if norm(q)<1e-12
            randn!(rng,q);_project_tangent!(q,spin,backend);_orthogonalize_columns!(q,X,j-1)
        end
        norm(q)>1e-12 || error("Unable to construct an independent tangent block")
        q ./= norm(q);X[:,j]=q;apply!(aq,q);AX[:,j]=aq
    end
    small=eigen(Symmetric((X'*AX+AX'*X)/2));X=X*small.vectors;AX=AX*small.vectors
    values=small.values
    P=zeros(n,0);AP=zeros(n,0);R=similar(X);W=similar(X)
    S=zeros(n,3block);AS=similar(S)
    best=nothing;best_ratio=Inf
    for iteration in 1:c.maximum_iterations
        R .= AX .- X.*reshape(values,1,:)
        residuals=[norm(view(R,:,j)) for j in 1:block]
        targets=atol .+ rtol.*abs.(values)
        ratio=maximum(residuals[1:count_modes]./targets[1:count_modes])
        if ratio<best_ratio
            best=HessianModes(values[1:count_modes].*scale.joules,copy(X[:,1:count_modes]),
                residuals[1:count_modes].*scale.joules,BitVector(residuals[1:count_modes].<=targets[1:count_modes]))
            best_ratio=ratio
        end
        if c.log_every>0 && (iteration==1 || iteration%c.log_every==0)
            @printf("[Block Hessian] iteration %d: modes=%d lowest=%+.6e max_residual=%.3e target_ratio=%.3e\n",
                iteration,count_modes,values[1],maximum(residuals[1:count_modes]),ratio)
            flush(stdout)
        end
        if ratio<=1
            # Re-evaluate the true HVP, independently of cached Ritz products.
            final_residuals=zeros(count_modes);final_values=zeros(count_modes)
            for j in 1:count_modes
                apply!(aq,view(X,:,j));final_values[j]=dot(view(X,:,j),aq)
                final_residuals[j]=norm(aq-final_values[j]*view(X,:,j))
            end
            flags=final_residuals .<= atol .+ rtol.*abs.(final_values)
            if all(flags)
                order=sortperm(final_values)
                return HessianModes(final_values[order].*scale.joules,copy(X[:,order]),
                    final_residuals[order].*scale.joules,BitVector(flags[order]))
            end
            for j in 1:block
                apply!(aq,view(X,:,j));AX[:,j]=aq
            end
            continue
        end
        _sps_precondition!(W,R,preconditioner,spin,backend)
        used=0
        # Orthonormalize both Q and H*Q consistently. Reuse products for X/P;
        # evaluate only the newly preconditioned residual directions.
        for (vectors,products) in ((X,AX),(W,nothing),(P,AP)),j in axes(vectors,2)
            copyto!(q,view(vectors,:,j));original_norm=norm(q)
            original_norm>0 || continue
            isnothing(products) || copyto!(aq,view(products,:,j))
            for pass in 1:2,k in 1:used
                coefficient=dot(view(S,:,k),q)
                BLAS.axpy!(-coefficient,view(S,:,k),q)
                isnothing(products) || BLAS.axpy!(-coefficient,view(AS,:,k),aq)
            end
            remaining=norm(q)
            remaining>1e-10original_norm || continue
            q ./= remaining
            if isnothing(products)
                apply!(aq,q)
            else
                aq ./= remaining
            end
            used+=1;S[:,used]=q;AS[:,used]=aq
        end
        used>block || error("Hessian block subspace stalled before residual convergence")
        Q=view(S,:,1:used);AQ=view(AS,:,1:used)
        projected=Q'*AQ
        small=eigen(Symmetric((projected+projected')/2))
        coefficients=small.vectors[:,1:block]
        # Local optimality span [X, preconditioned residual, previous direction].
        P=Matrix(view(S,:,block+1:used)*view(coefficients,block+1:used,:))
        AP=Matrix(view(AS,:,block+1:used)*view(coefficients,block+1:used,:))
        X=Q*coefficients;AX=AQ*coefficients;values=small.values[1:block]
    end
    isnothing(on_unconverged) || on_unconverged(best)
    error("Hessian block modes did not converge within $(c.maximum_iterations) iterations; best target ratio=$best_ratio")
end
