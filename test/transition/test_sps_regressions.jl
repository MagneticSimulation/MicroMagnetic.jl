using MicroMagnetic, LinearAlgebra, Test, Random
LinearAlgebra.BLAS.set_num_threads(1)
set_backend("CPU")
set_precision(Float64)
function sps_regression_macrospin(moment=1.0)
    s=Sim(CubicMesh(nx=1,ny=1,nz=1);driver="SD",save_data=false)
    set_mu_s(s,moment)
    add_anis(s,meV;axis=(1,0,0))
    add_anis(s,-0.5meV;axis=(0,0,1))
    s
end
@testset "SPS repair regression" begin
    m=normalize([0.3,0.8,0.2])
    a=relax_transition(()->sps_regression_macrospin(1.0),m;gradient_tolerance=1e-9meV,maximum_steps=1000)
    b=relax_transition(()->sps_regression_macrospin(mu_B),m;gradient_tolerance=1e-9meV,maximum_steps=1000)
    @test a.converged && b.converged
    @test a.energy/meV ≈ -0.5 atol=1e-9 # anisotropy includes constant offsets
    @test a.spin ≈ b.spin atol=1e-10
    short=relax_transition(()->sps_regression_macrospin(1.0),m;gradient_tolerance=1e-12meV,maximum_steps=1)
    @test !short.converged
    @test short.spin != m
    for (spin,index) in [([1.,0,0],0),([0.,1,0],1),([0.,0,1],2)]
        modes=compute_hessian_modes(sps_regression_macrospin,spin;n_modes=2,krylov_dimension=3,maximum_restarts=3,residual_tolerance=1e-10meV,finite_difference_step=1e-5,relative_residual_tolerance=1e-8)
        @test MicroMagnetic._certified_hessian_index(modes,1e-8meV)==index
        @test maximum(modes.residuals)/meV<1e-8
    end
    uncertain=HessianModes([-meV,meV],zeros(3,2),[2meV,0.0],BitVector([false,true]))
    @test isnothing(MicroMagnetic._certified_hessian_index(uncertain,1e-8meV))
    @test_throws ErrorException find_transitions(sps_regression_macrospin,m;require_gneb_convergence=false)
    angles=range(0,pi,length=9)
    path=reduce(hcat,([cos(t),sin(t),0.2sin(t)]/norm([cos(t),sin(t),0.2sin(t)]) for t in angles))
    band=GNEB(sps_regression_macrospin,path)
    before=copy(band.images)
    MicroMagnetic._gneb_velocity_projection_step!(band,100.0,1.0,0.002)
    @test maximum([MicroMagnetic._spin_rms_distance(before[:,i],band.images[:,i],band.backend.active_cpu) for i in 1:9])<=0.002+1e-12
    @test band.images[:,1]==before[:,1] && band.images[:,end]==before[:,end]
    @test_throws ErrorException GNEB(sps_regression_macrospin,hcat([1.,0,0],[1.,0,0],[-1.,0,0]))
    saddle=find_saddle(sps_regression_macrospin,[1.,0,0],[0.,1,0];maximum_steps=1500,step_size=0.03,mode_update_every=1,n_modes=2,krylov_dimension=3,gradient_tolerance=1e-7meV,eigenvalue_tolerance=1e-8meV,residual_tolerance=1e-10meV,solver=:fire)
    @test saddle.first_order && saddle.converged
    @test saddle.maximum_gradient/meV<1e-7
    @test abs(saddle.spin[1])<1e-6
    # An exact higher-mode warm start must not conceal the lower mode.
    for basis in (:projective,:full_2N)
        modes=compute_hessian_modes(sps_regression_macrospin,[0.,1,0];
            initial_modes=[0.,0,1],n_modes=2,krylov_dimension=3,
            maximum_restarts=4,finite_difference_step=1e-5,
            residual_tolerance=1e-9meV,relative_residual_tolerance=1e-7,tangent_basis=basis)
        @test modes.eigenvalues[1]/meV ≈ -2 atol=1e-6
    end
    fire=GNEB(sps_regression_macrospin,path;name="")
    fire.velocity .= 1e6 .* fire.forces ./ meV
    MicroMagnetic._gneb_fire_step!(fire,.05,.1,10,.002)
    @test maximum([MicroMagnetic._maximum_site_norm(fire.velocity[:,i],fire.backend)*.05 for i in 2:8]) <= .002+1e-12
    relax_gneb!(fire;maximum_steps=1,force_tolerance=1e-30,save_data_every=-1)
    @test fire.history[end].maximum_force==fire.maximum_force
    @test fire.converged==(fire.maximum_force<1e-30)

    atlas=GNEB(sps_regression_macrospin,path;name="")
    initial_images=copy(atlas.images)
    relax_gneb!(atlas;solver=:lbfgs_atlas,maximum_steps=1,maximum_step=.0001,force_tolerance=1e-30,save_data_every=-1)
    @test maximum([MicroMagnetic._spin_rms_distance(initial_images[:,i],atlas.images[:,i],atlas.backend.active_cpu) for i in 1:9]) <= .0001+1e-10
    old_result=TransitionResult(uncertain,TransitionPath[],NamedTuple[])
    @test_throws ErrorException find_transitions(sps_regression_macrospin,[1.,0,0];resume_result=old_result)

end
