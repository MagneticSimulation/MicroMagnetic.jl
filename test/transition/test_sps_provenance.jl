using MicroMagnetic,Test,LinearAlgebra
@testset "SPS model provenance" begin
    for micro in (false,true)
        sim=micro ? Sim(FDMesh(nx=3,dx=2e-9,dy=2e-9,dz=2e-9);driver="SD",save_data=false) :
                    Sim(CubicMesh(nx=3);driver="SD",save_data=false)
        micro ? set_Ms(sim,8e5) : set_mu_s(sim,mu_B)
        anis=add_anis(sim,micro ? 1e5 : meV)
        field=add_zeeman(sim,(0,0,micro ? 1e5 : 1.))
        init_m0(sim,Tuple(normalize([.1,.2,1.])))
        a=energy_adapter(sim)
        digest()=MicroMagnetic._sps_model_provenance(a,sim.spin)["model_sha256"]
        original=digest()
        energy_gradient(a)
        @test digest()==original
        anis.Ku = Array(anis.Ku)
        anis.Ku[1]*=2
        @test digest()!=original
        anis.Ku[1]/=2
        @test digest()==original
        field.Hx = Array(field.Hx)
        field.Hx[1]=1.
        @test digest()!=original
        field.Hx[1]=0.
        set_pinning(sim, [true,false,false])
        @test digest()!=original
        a=energy_adapter(sim)
        pinned=digest()
        sim.spin[1:3].=-sim.spin[1:3]
        @test digest()!=pinned
        source=MicroMagnetic._sps_source_provenance()
        @test length(source["source_sha256"])==64
        @test haskey(source["files"],"transition/spirit.jl")
    end
end

@testset "MMF checkpoint reproduces an interrupted run" begin
    create=()->energy_test_atom(moment=mu_B)
    o=SPSOptions(energy_scale=meV,n_modes=2,krylov_dimension=4,maximum_krylov_dimension=4,
        maximum_restarts=4,saddle_steps=400,time_step=.1)
    m=[1.,0,0];v=[0.,1.,0]
    continuous=find_saddle(create,m,v,o)
    @test continuous.first_order
    mktempdir() do folder
        path=joinpath(folder,"mmf.jls")
        interrupt=(step,spin,item)->(step==13 && throw(InterruptException()))
        @test_throws InterruptException find_saddle(create,m,v,o;checkpoint_file=path,
            checkpoint_every=5,on_step=interrupt)
        @test isfile(path)
        restored=find_saddle(create,m,v,o;resume_checkpoint=path)
        @test restored.first_order
        @test restored.steps==continuous.steps
        @test restored.spin≈continuous.spin atol=1e-13 rtol=1e-13
        @test restored.eigenvalues≈continuous.eigenvalues atol=1e-33 rtol=1e-11
        @test_throws ArgumentError find_saddle(create,m,-v,o;resume_checkpoint=path)
        @test_throws ArgumentError find_saddle(create,m,v,o;resume_checkpoint=path,
            eigen_options=SPSEigenOptions(method=:lobpcg))
        altered=()->energy_test_atom(moment=mu_B,scale=2meV)
        @test_throws ArgumentError find_saddle(altered,m,v,o;resume_checkpoint=path)
    end
end
