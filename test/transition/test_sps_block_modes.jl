using MicroMagnetic,Test,LinearAlgebra,Random
function block_test_sim(;micro=false,hole=false)
    mesh=micro ? FDMesh(nx=6,ny=4,nz=1,dx=2e-9,dy=2e-9,dz=2e-9) : CubicMesh(nx=6,ny=4,nz=1)
    s=Sim(mesh;driver="SD",save_data=false)
    micro ? set_Ms(s,8e5) : set_mu_s(s,1.)
    add_exch(s,micro ? 1.3e-11 : meV)
    add_anis(s,micro ? 5e4 : .2meV;axis=(0,0,1))
    init_m0(s,(0,0,1))
    set_pinning(s,vec([i==1 || i==6 || (hole && i==3 && j==2) for i in 1:6,j in 1:4]))
    s
end
@testset "Block spectrum and exchange preconditioner" begin
    o=SPSOptions(n_modes=4,krylov_dimension=40,eig_atol=1e-9,eig_rtol=1e-9)
    c=SPSEigenOptions(method=:lobpcg,preconditioner=:exchange,log_every=0)
    for micro in (false,true)
        b=MicroMagnetic._TransitionBackend(()->block_test_sim(;micro))
        m=copy(b.evaluator.spin);a=energy_adapter(b.evaluator)
        p=MicroMagnetic._sps_preconditioner(b,a.scale,2,c)
        r=randn(MersenneTwister(17),length(m),2)
        for j in 1:2
            MicroMagnetic._project_tangent!(view(r,:,j),m,b)
        end
        z=similar(r);MicroMagnetic._sps_precondition!(z,r,p,m,b)
        @test all(isfinite,z)
        @test dot(r[:,1],z[:,1])>0
        @test dot(r[:,1],z[:,2])≈dot(r[:,2],z[:,1]) atol=1e-10 rtol=1e-10
        @test z[1:3,:]==zeros(3,2)
        h=MicroMagnetic._sps_modes(b,m,a.scale,o;eigen_options=c)
        ref=MicroMagnetic._sps_modes(b,m,a.scale,o)
        @test all(h.converged)
        @test h.eigenvalues/a.scale.joules≈ref.eigenvalues/a.scale.joules atol=1e-8 rtol=1e-8
        @test h.eigenvectors'*h.eigenvectors≈Matrix{Float64}(I,4,4) atol=1e-10
        @test all(h.residuals/a.scale.joules .<= o.eig_atol .+ o.eig_rtol*abs.(h.eigenvalues/a.scale.joules))
        # This model has paired degenerate modes; compare spectra and subspaces,
        # never the arbitrary sign or basis of a degenerate eigenspace.
        @test h.eigenvalues[1]≈h.eigenvalues[2] rtol=1e-9
        @test norm(h.eigenvectors*h.eigenvectors'-ref.eigenvectors*ref.eigenvectors')<1e-6
        bad=SPSEigenOptions(method=:lobpcg,maximum_iterations=1,log_every=0)
        saved=Ref{Any}(nothing)
        @test_throws ErrorException MicroMagnetic._compute_hessian_modes_block(b,m,a.scale,o,bad;
            on_unconverged=x->(saved[]=x))
        @test !isnothing(saved[]) && !all(saved[].converged)
        hole=MicroMagnetic._TransitionBackend(()->block_test_sim(;micro,hole=true))
        @test isnothing(MicroMagnetic._sps_preconditioner(hole,a.scale,2,SPSEigenOptions()))
        @test_throws ArgumentError MicroMagnetic._sps_preconditioner(hole,a.scale,2,c)
    end
    @test_throws ArgumentError MicroMagnetic._validate_eigen_options(SPSEigenOptions(method=:invalid))
end

@testset "Block backend complete SPS and checkpoint identity" begin
    o=SPSOptions(energy_scale=meV,n_modes=2,krylov_dimension=4,maximum_krylov_dimension=8,
        saddle_steps=3000,neb_steps=5000,ci_steps=5000,images=15)
    c=SPSEigenOptions(method=:lobpcg,log_every=0)
    for micro in (false,true)
        create=()->spirit_test_sim(;micro)
        mktempdir() do folder
            r=find_transitions(create,[1.,0,0],o;eigen_options=c,mode_indices=[1],
                directions=(1,),output_folder=folder,progress_every=0)
            @test length(r.transitions)==1
            @test r.attempts[1].status==:accepted
            @test r.transitions[1].forward_barrier/meV≈1 atol=1e-6
            data=MicroMagnetic.JSON.parsefile(joinpath(folder,"configuration.json"))
            @test data["eigen_options"]["method"]=="lobpcg"
            a=energy_adapter(create();energy_scale=meV)
            id=MicroMagnetic._sps_checkpoint_identity(a,[1.,0,0],[0.,1,0],o,1;eigen_options=c)
            other=MicroMagnetic._sps_checkpoint_identity(a,[1.,0,0],[0.,1,0],o,1)
            @test id!=other
        end
    end
end
