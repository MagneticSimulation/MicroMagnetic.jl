using MicroMagnetic, Test, LinearAlgebra
set_backend("CPU")
set_precision(Float64)
BLAS.set_num_threads(1)

function energy_test_atom(;moment=1.0,scale=meV,n=1)
    sim=Sim(CubicMesh(nx=n,ny=1,nz=1);driver="SD",save_data=false)
    set_mu_s(sim,moment)
    add_anis(sim,scale;axis=(1,0,0))
    add_anis(sim,-0.5scale;axis=(0,0,1))
    init_m0(sim,(0.3,0.8,0.2))
    sim
end
function energy_test_micro(;n=1)
    sim=Sim(FDMesh(nx=n,ny=1,nz=1,dx=1e-9,dy=1e-9,dz=1e-9);driver="SD",save_data=false)
    set_Ms(sim,8e5)
    add_anis(sim,meV/1e-27;axis=(1,0,0))
    add_anis(sim,-0.5meV/1e-27;axis=(0,0,1))
    init_m0(sim,(0.3,0.8,0.2))
    sim
end

@testset "Energy adapters and native SD" begin
    a=energy_test_atom(); b=energy_test_micro()
    aa=energy_adapter(a;energy_scale=meV); ab=energy_adapter(b;energy_scale=meV)
    ga=energy_gradient(aa); gb=energy_gradient(ab)
    @test ga.energy/meV ≈ gb.energy/meV atol=1e-12
    @test ga.gradient/meV ≈ gb.gradient/meV atol=1e-12
    @test ga.euclidean_gradient/meV ≈ gb.euclidean_gradient/meV atol=1e-12
    v=normalize(cross(a.spin,[0.,0,1])); h=1e-5
    ep=energy_gradient(aa,cos(h)*a.spin+sin(h)*v).energy
    em=energy_gradient(aa,cos(h)*a.spin-sin(h)*v).energy
    @test (ep-em)/(2h*meV) ≈ dot(ga.gradient,v)/meV rtol=1e-8
    r0=relax(a;stopping_force=1e-10,energy_scale=meV,max_steps=0)
    @test !r0.converged && r0.reason==:max_steps
    states=[]
    for (sim,sc) in [(a,meV),(b,meV),(energy_test_atom(moment=mu_B),meV),
                     (energy_test_atom(scale=meV*1e8),meV*1e8),
                     (energy_test_atom(scale=meV*1e-8),meV*1e-8)]
        r=relax(sim;stopping_force=1e-8,energy_scale=sc,max_steps=1000,save_trajectory_every=2)
        @test r.converged
        @test r.reason==:converged
        @test r.maximum_force<=1e-8
        @test r.energy/sc ≈ -0.5 atol=1e-10
        @test all(x->x.maximum_rotation<=0.05+1e-12,r.history)
        @test r.trajectory[:,end]==sim.spin
        @test energy_gradient(energy_adapter(sim;energy_scale=sc)).energy==r.energy
        push!(states,copy(sim.spin))
    end
    @test all(s->norm(s-states[1])<1e-7,states)
    @test energy_adapter(energy_test_atom()).scale.joules≈meV
    @test energy_adapter(energy_test_micro()).scale.joules>0
    @test_throws ArgumentError EnergyScale(0)
    @test_throws ArgumentError energy_gradient(aa,zeros(3))
    @test_throws ArgumentError relax(a;stopping_force=-1)
end

@testset "Native interpolation boundaries" begin
    z=[0.,0,1]
    for t in (0.,0.25,0.5,1.)
        @test MicroMagnetic.slerp(z,z,t,1)≈z
        r=MicroMagnetic.slerp(z,-z,t,1)
        @test all(isfinite,r) && norm(r)≈1
        t==0 && @test r≈z
        t==1 && @test r≈-z
    end
    states=([1.,0,0],[0.,1,0],[-1.,0,0])
    @test MicroMagnetic.init_images(states,[0,0],1)==hcat(states...)
    @test_throws ArgumentError MicroMagnetic.init_images(states,[-1,1],1)
end

@testset "Native reduced-energy NEB" begin
    for create in (energy_test_atom,energy_test_micro)
        sim=create()
        neb=NEB(sim,[[1.,0,0],normalize([0.,1,0.2]),[-1.,0,0]],[4,4];
                driver="SD",force_units=:reduced_energy,energy_scale=meV,name="energy_neb_test")
        @test neb.spring_constant==1
        before=copy(neb.spin)
        trial=copy(before)
        trial[1:3].=normalize([0.1,0.5,0.8])
        MicroMagnetic.effective_field_energy(neb,trial)
        expected=energy_gradient(energy_adapter(sim;energy_scale=meV),trial[1:3])
        @test neb.energy_cpu[2]/meV≈expected.energy/meV
        @test neb.field[1:3]≈-expected.gradient/meV
        @test neb.spin==before
        r=relax(neb;stopping_force=1e-6,max_steps=5000,save_data_every=0)
        @test r.converged
        @test r.maximum_force<=1e-6
        @test neb.image_l==[1.,0,0] && neb.image_r==[-1.,0,0]
        neb.clib_image=argmax(neb.energy_cpu[2:end-1])
        ci=relax(neb;stopping_force=1e-7,max_steps=5000,save_data_every=0)
        @test ci.converged
        @test (maximum(neb.energy_cpu)-neb.energy_cpu[1])/meV≈1 atol=1e-6
        @test_throws ArgumentError relax(neb;max_steps=1)
    end
end
