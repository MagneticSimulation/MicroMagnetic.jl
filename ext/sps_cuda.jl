using LinearAlgebra, Random
const SPSMM = MicroMagnetic

# Device work stays on the GPU between Rayleigh-Ritz projections. Only the
# small Gram problems, convergence tests and final Ritz pairs go to the host.
function _sps_gpu_basis(W, against)
    norms = sqrt.(sum(abs2,W;dims=1))
    W ./= max.(norms,eps(Float64))
    for pass in 1:2, Q in against
        W .-= Q*(Q'*W)
    end
    G=Array(W'*W)
    e=eigen(Symmetric((G+G')/2))
    good=findall(>(max(1e-15,maximum(e.values)*1e-12)),e.values)
    isempty(good) && return nothing
    return W*CuArray(e.vectors[:,good] ./ sqrt.(e.values[good]'))
end

function _sps_gpu_preconditioner(b,s,c)
    p=SPSMM._sps_preconditioner(b,s,1,c;symbol_only=true)
    isnothing(p) && return nothing
    # Orthogonal DST-I matrices. For these finite grids three BLAS products
    # avoid one host FFT and two PCIe transfers for every residual block.
    mat(n)=CuArray([sqrt(2/(n+1))*sinpi(i*j/(n+1)) for i=1:n,j=1:n])
    sizes=size(p.denominator)
    maximum(sizes)>512 && return nothing
    (;p.ranges,p.dimensions,denominator=CuArray(p.denominator),basis=mat.(sizes))
end
function _sps_gpu_dst(X,basis)
    for D in basis
        a,b,c,t=size(X)
        Y=D*reshape(X,a,:)
        X=permutedims(reshape(Y,a,b,c,t),(2,3,1,4))
    end
    X
end
function _sps_gpu_inverse(R,p)
    isnothing(p) && return copy(R)
    cols=size(R,2)
    B=reshape(R,3,p.dimensions...,cols)
    V=permutedims(B[:,p.ranges...,:],(2,3,4,1,5))
    Z=_sps_gpu_dst(reshape(V,size(p.denominator)...,:),p.basis)
    Z ./= p.denominator
    Z=_sps_gpu_dst(Z,p.basis)
    W=CUDA.zeros(Float64,size(B))
    @views W[:,p.ranges...,:] .= permutedims(reshape(Z,size(p.denominator)...,3,cols),(4,1,2,3,5))
    reshape(W,size(R))
end

function sps_cuda_modes(create,x,scale,o,c,k,starts,seed)
    CUDA.functional() || error("CUDA unavailable")
    bytes=sizeof(Float64)*length(x)
    width=k+c.block_extra
    needed=38width*bytes
    if needed>=0.70*CUDA.free_memory()
        # Cached free blocks from the preceding Ritz solve are reusable.
        GC.gc(false)
        CUDA.reclaim()
        needed < 0.70*CUDA.free_memory() || error("insufficient free GPU workspace")
    end
    b=SPSMM._TransitionBackend(create)
    width=min(width,2count(b.active_cpu))
    spin=CuArray(x)
    ctx=SPSMM._prepare_transition_hessian(b,spin)
    isnothing(ctx) && error("GPU block solver requires an affine field")
    pre=_sps_gpu_preconditioner(b,scale,c)
    sim=b.evaluator
    function tangent!(X)
        for j in axes(X,2)
            SPSMM._project_tangent!(view(X,:,j),spin,b)
        end
        X
    end
    hvp! = SPSMM._transition_affine_hessian_kernel!(SPSMM.default_backend[],SPSMM.groupsize[])
    function apply(X)
        Y=similar(X)
        for j in axes(X,2)
            v=view(X,:,j)
            copyto!(sim.spin,v)
            SPSMM.effective_field_energy(sim,sim.spin,0.)
            hvp!(view(Y,:,j),sim.field,ctx.constant_field,ctx.base_gradient,spin,v,
                b.weights,b.active;ndrange=length(b.active_cpu))
        end
        Y ./= scale.joules
        tangent!(Y)
    end
    M=randn(MersenneTwister(seed),length(x),width)
    if !isnothing(starts)
        keep=min(size(starts,2),width)
        @views M[:,1:keep] .= starts[:,1:keep]
    end
    X=_sps_gpu_basis(tangent!(CuArray(M)),())
    !isnothing(X) && size(X,2)>=k || error("GPU starting block rank deficient")
    width=size(X,2)
    P=AP=nothing
    AX=apply(X)
    for iteration in 1:c.maximum_iterations
        G=Array(X'*AX)
        d=eigen(Symmetric((G+G')/2))
        U=CuArray(d.vectors)
        X=X*U
        AX=AX*U
        R=AX .- X .* CuArray(reshape(d.values,1,:))
        residual=vec(Array(sum(abs2,R;dims=1))).^0.5
        if all(residual[1:k] .<= o.eig_atol .+ o.eig_rtol.*abs.(d.values[1:k]))
            return Array(X[:,1:k]),iteration
        end
        W=_sps_gpu_basis(tangent!(_sps_gpu_inverse(R,pre)),isnothing(P) ? (X,) : (X,P))
        isnothing(W) && error("GPU residual block lost rank")
        AW=apply(W)
        D=isnothing(P) ? W : hcat(W,P)
        AD=isnothing(P) ? AW : hcat(AW,AP)
        Q=hcat(X,D)
        AQ=hcat(AX,AD)
        G=Array(Q'*AQ)
        d=eigen(Symmetric((G+G')/2))
        U=CuArray(d.vectors[:,1:width])
        X=Q*U
        AX=AQ*U
        # Construct the conjugate direction in the small coefficient
        # space. The identical transformations on AQ preserve A*P.
        B=copy(d.vectors[:,1:width])
        B[1:width,:].=0
        A=view(d.vectors,:,1:width)
        for _=1:2
            B .-= A*(A'*B)
        end
        fac=svd(B)
        rank=count(>(1e-10),fac.S)
        if rank==0 || iteration%20==0
            P=AP=nothing
            X=_sps_gpu_basis(tangent!(X),())
            !isnothing(X) && size(X,2)==width || error("GPU Ritz block lost rank")
            AX=apply(X)
        else
            C=CuArray(fac.U[:,1:rank])
            P=Q*C
            AP=AQ*C
        end
    end
    error("GPU low spectrum did not converge")
end
