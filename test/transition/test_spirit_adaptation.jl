using MicroMagnetic, Test, LinearAlgebra
set_backend("CPU");set_precision(Float64);BLAS.set_num_threads(1)
function spirit_test_sim(;micro=false)
    s=Sim(micro ? FDMesh(nx=1,ny=1,nz=1,dx=1e-9,dy=1e-9,dz=1e-9) : CubicMesh(nx=1,ny=1,nz=1);driver="SD",save_data=false)
    micro ? set_Ms(s,8e5) : set_mu_s(s,1.)
    add_anis(s,meV/(micro ? 1e-27 : 1.);axis=(1,0,0))
    add_anis(s,-0.5meV/(micro ? 1e-27 : 1.);axis=(0,0,1))
    init_m0(s,[1.,0,0])
    s
end
@testset "Native complete SPS workflow" begin
    o=SPSOptions(energy_scale=meV,n_modes=2,krylov_dimension=4,maximum_krylov_dimension=8,
                 saddle_steps=3000,finite_difference_step=1e-5,eig_atol=1e-8,
                 neb_steps=5000,ci_steps=5000,images=15)
    for micro in (false,true)
        mktempdir() do folder
            r=find_transitions(()->spirit_test_sim(;micro),[1.,0,0],o;
                mode_indices=[1],directions=(1,),output_folder=folder,
                branch_check_angles=(0.01,0.06),model_metadata=Dict("micro"=>micro))
            @test r.minimum_report.converged
            @test length(r.transitions)==1
            @test r.attempts[1].status==:accepted
            if !isempty(r.transitions)
                p=r.transitions[1]
                @test p.forward_barrier/meV≈1 atol=1e-6
                @test p.saddle.first_order && p.valid
                @test p.ordinary_converged && p.climbing_converged
                @test p.maximum_force/meV<=o.ci_force_tol
            else
                @show r.attempts
            end
            @test isfile(joinpath(folder,"configuration.json"))
            @test_throws ArgumentError find_transitions(spirit_test_sim,[1.,0,0],o;output_folder=folder)
        end
    end
end
@testset "Official MMF branch rules" begin
    o=SPSOptions(energy_scale=meV,n_modes=2,krylov_dimension=4,maximum_krylov_dimension=8)
    v=[0.,1,0]; g=[0.,2,3]; G=[10.,2,3]
    # A different lowest mode already being negative triggers reflection,
    # even when the selected curvature is still positive.
    f,b,c=MicroMagnetic._spirit_force(G,g,v,-1.,2.,o)
    @test f==[0.,2,-3] && b==:negative_reflection
    f,b,c=MicroMagnetic._spirit_force(G,g,v,1.,2.,o)
    @test f==g && b==:convex_ascent
    @test c≈2/norm(G)
    f,b,c=MicroMagnetic._spirit_force([10.,0,3],[0.,0,3],v,1.,2.,o)
    @test f==[0.,0,-3] && b==:orthogonal_reflection
    f,b,c=MicroMagnetic._spirit_force([10.,0,3],[0.,0,3],v,1.,0.,o)
    @test f==[0.,0,3] && b==:zero_ascent
    f,b,c=MicroMagnetic._spirit_force(zeros(3),zeros(3),v,0.,0.,o)
    @test all(isfinite,f) && c==0
    spin=[1.,0,0]; modes=HessianModes([1.,2.],[0. 0.;0. 1.;1. 0.],[0.,0.],trues(2))
    previous=MicroMagnetic._spirit_coordinates(spin,v,trues(1))
    idx,ov=MicroMagnetic._spirit_tracked_mode(previous,1,spin,modes,trues(1),o)
    @test idx==2 && ov[2]≈1
end
@testset "Official-policy saddle in both models" begin
    o=SPSOptions(energy_scale=meV,n_modes=2,krylov_dimension=4,maximum_krylov_dimension=8,
                 saddle_steps=3000,finite_difference_step=1e-5,eig_atol=1e-8)
    for micro in (false,true)
        s=find_saddle(()->spirit_test_sim(;micro),[1.,0,0],[0.,1,0],o)
        @test s.converged && s.first_order
        @test s.negative_mode_count==1
        @test s.maximum_gradient/meV<=o.saddle_force_tol
        @test abs(s.spin[2])≈1 atol=1e-6
        @test s.energy/meV≈0.5 atol=1e-6
        @test any(x->x.branch==:convex_ascent,s.history)
        @test any(x->x.branch==:negative_reflection,s.history)
    end
end
