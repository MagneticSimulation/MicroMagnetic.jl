using MicroMagnetic, Test, LinearAlgebra
set_backend("CPU")
set_precision(Float64)
BLAS.set_num_threads(1)

function adaptive_single_spin(;micro=false)
    mesh = micro ? FDMesh(nx=1,ny=1,nz=1,dx=1e-9,dy=1e-9,dz=1e-9) : CubicMesh(nx=1)
    sim = Sim(mesh;driver="SD",save_data=false)
    micro ? set_Ms(sim,8e5) : set_mu_s(sim,mu_B)
    K = micro ? meV/1e-27 : meV
    add_anis(sim,K;axis=(1,0,0))
    add_anis(sim,-0.5K;axis=(0,0,1))
    init_m0(sim,(1,0,0))
    sim
end

@testset "Adaptive tracking and step safety" begin
    c = SPSAdaptiveOptions()
    guide = normalize([1.,2.,0.])
    U = [0. -1. 0.;1. 0. 0.;0. 0. 1.]
    modes = HessianModes([1.,1.0001,3.],U,zeros(3),trues(3))
    t = MicroMagnetic._adaptive_track(guide,modes,1e-6,c)
    @test t.cluster_size==2 && t.overlap≈1 && t.mode≈guide
    @test !t.negative
    @test isnothing(MicroMagnetic._adaptive_track(normalize(ones(3)),
        HessianModes([1.,2.,3.],U,zeros(3),trues(3)),1e-6,c))
    split_modes = HessianModes([-1.0001,-0.9999,3.],U,zeros(3),trues(3))
    t = MicroMagnetic._adaptive_track(guide,split_modes,1.,c)
    @test t.negative && t.cluster_size==1
    @test MicroMagnetic._adaptive_bb(1.,[1.],[.99])≈1.6
    @test MicroMagnetic._adaptive_bb(1.,[1.],[-10.])≈0.25
    @test_throws ArgumentError MicroMagnetic._validate_adaptive(SPSAdaptiveOptions(escape_steps=0),SPSOptions())
    @test_throws ArgumentError MicroMagnetic._validate_sps_options(SPSOptions(maximum_step=pi/2))
    angles = 0.:.1:.4
    chain = reduce(hcat,([cos(x),sin(x),0.] for x in angles))
    d = MicroMagnetic._sps_band_diagnostics(chain,[0.,2.,1.,3.,0.],collect(angles),1e-6)
    @test d.valley_images_zero_based==[2]
    @test d.spacing_ratio≈1 && all(x->x≈.1,d.max_site_angle_rad_per_segment)
    @test_throws ErrorException MicroMagnetic._sps_band_diagnostics(chain,
        [0.,2.,1.,3.,0.],[0.,.1,.1,.3,.4],1e-6)
end

@testset "Adaptive MMF, branch descent and CI" begin
    o = SPSOptions(energy_scale=meV,n_modes=2,krylov_dimension=4,maximum_krylov_dimension=4,
                   seed_angle=.01,maximum_step=.05,saddle_steps=300,images=15)
    c = SPSAdaptiveOptions()
    m,v = [1.,0,0],[0.,1,0]
    for micro in (false,true)
        create = ()->adaptive_single_spin(;micro)
        eo = SPSEigenOptions(method=micro ? :lobpcg : :lanczos,log_every=0)
        mktempdir() do folder
            r = find_transitions(create,m,o;mode_indices=[1],directions=(-1,1),
                adaptive=c,eigen_options=eo,output_folder=folder,progress_every=0,
                branch_check_angles=(.01,.06))
            @test all(x->x.status==:accepted,r.attempts)
            @test all(x->isempty(x.band_diagnostics.valley_images_zero_based),r.candidates)
            @test length(r.transitions)==2
            for path in r.transitions
                @test path.forward_barrier/meV≈1 atol=1e-7
                @test path.saddle.first_order && path.saddle.negative_mode_count==1
                @test path.ordinary_converged && path.climbing_converged
                hist = path.saddle.history
                @test first(hist).maximum_rotation≈.01
                @test hist[2].maximum_rotation>first(hist).maximum_rotation
                @test all(h->0<h.maximum_rotation<=o.maximum_step+1e-12,hist)
                @test any(h->h.update==:reflection,hist)
                @test last(hist).reduced_gradient <= o.saddle_force_tol
            end
            data = MicroMagnetic.JSON.parsefile(joinpath(folder,"configuration.json"))
            @test data["policy"]=="adaptive_geodesic_bb"
            @test data["adaptive"]["escape_steps"]==c.escape_steps
        end
    end
    exhausted = find_transitions(adaptive_single_spin,m,o;mode_indices=[1],directions=(1,),
        adaptive=SPSAdaptiveOptions(escape_steps=2),progress_every=0)
    @test only(exhausted.attempts).status==:escape_exhausted && isempty(exhausted.transitions)
    @test only(exhausted.candidates).saddle.steps==2
    mktempdir() do dir
        path = joinpath(dir,"state.jls")
        full = find_saddle(adaptive_single_spin,m,v,o;adaptive=c)
        @test full.first_order && full.spin[2]>0
        for branch in (:escape,:reflection)
            stop = (i,state,item)->(item.update==branch && throw(InterruptException()))
            @test_throws InterruptException find_saddle(adaptive_single_spin,m,v,o;adaptive=c,
                on_step=stop,checkpoint_file=path,checkpoint_every=1)
            resumed = find_saddle(adaptive_single_spin,m,v,o;adaptive=c,resume_checkpoint=path)
            @test resumed.first_order && resumed.spin≈full.spin && resumed.history==full.history
            @test_throws ArgumentError find_saddle(adaptive_single_spin,m,v,o;
                adaptive=SPSAdaptiveOptions(escape_steps=50),resume_checkpoint=path)
        end
    end
end
