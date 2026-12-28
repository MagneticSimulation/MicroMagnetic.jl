using MicroMagnetic,Test,LinearAlgebra,Random
set_backend("CPU");set_precision(Float64);BLAS.set_num_threads(1)
function micro_hessian_fixture(;demag=false,void=false)
    s=Sim(FDMesh(nx=3,ny=2,nz=1,dx=2e-9,dy=2e-9,dz=2e-9);driver="SD",save_data=false)
    set_Ms(s, void ? [8e5,0.,8e5,8e5,8e5,8e5] : 8e5)
    set_pinning(s, [true,false,false,false,false,false])
    add_exch(s,1.3e-11);add_dmi(s,1e-3);add_anis(s,5e4;axis=(0,0,1));add_zeeman(s,(0,0,1e5))
    demag && add_demag(s)
    init_m0(s,(i,j,k,dx,dy,dz)->normalize([0.1i,0.2j,1.]))
    s
end
@testset "Micro HVP including DMI, pinning and demag" begin
    for demag in (false,true),void in (false,true)
        create=()->micro_hessian_fixture(;demag,void)
        b=MicroMagnetic._TransitionBackend(create)
        a=energy_adapter(b.evaluator);m=copy(b.evaluator.spin)
        v=randn(MersenneTwister(12),length(m));u=randn(MersenneTwister(13),length(m))
        MicroMagnetic._normalize_tangent!(v,m,b);MicroMagnetic._normalize_tangent!(u,m,b)
        context=MicroMagnetic._prepare_transition_hessian(b,m)
        @test isnothing(context)==void
        Hv=similar(m);Hu=similar(m)
        MicroMagnetic._apply_transition_hessian!(Hv,b,m,v,1e-5,context)
        MicroMagnetic._apply_transition_hessian!(Hu,b,m,u,1e-5,context)
        E0=a.scale.joules
        @test dot(u,Hv)/E0≈dot(v,Hu)/E0 atol=1e-7 rtol=1e-7
        h=1e-4;p=similar(m);q=similar(m)
        MicroMagnetic._geodesic_step!(p,m,v,h,b);MicroMagnetic._geodesic_step!(q,m,v,-h,b)
        e=energy_gradient(a,m);ep=energy_gradient(a,p);em=energy_gradient(a,q)
        @test (ep.energy-em.energy)/(2h*E0)≈dot(e.gradient,v)/E0 atol=1e-5 rtol=1e-6
        @test (ep.energy+em.energy-2e.energy)/(h*h*E0)≈dot(v,Hv)/E0 atol=1e-4 rtol=1e-5
        @test Hv[1:3]==zeros(3)
        @test p[1:3]==m[1:3]
        if void
            @test Hv[4:6]==zeros(3)
        end
    end
end
