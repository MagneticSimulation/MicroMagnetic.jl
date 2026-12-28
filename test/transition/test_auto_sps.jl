using MicroMagnetic, Test, LinearAlgebra
function auto_test_spin(;micro=false)
    mesh=micro ? FDMesh(nx=1,ny=1,nz=1,dx=1e-9,dy=1e-9,dz=1e-9) : CubicMesh(nx=1)
    s=Sim(mesh;driver="SD",save_data=false)
    micro ? set_Ms(s,8e5) : set_mu_s(s,mu_B)
    K=micro ? meV/1.e-27 : meV
    add_anis(s,K;axis=(1,0,0));add_anis(s,-0.5K;axis=(0,0,1))
    init_m0(s,(1.,0,0))
    s
end

@testset "Automatic spectra, minima, band and graph" begin
    mm=MicroMagnetic
    set_backend("cpu");set_precision(Float64)
    @test mm._auto_valleys([0.,1.,0.5,0.5,1.,0.],1e-6)==[3]
    @test isempty(mm._auto_valleys([0.,1.,1. - 1e-9,1.,0.],1e-6))
    angles=collect(range(0,pi;length=31))
    X=reduce(hcat,([cos(a),sin(a),0.] for a in angles))
    Y=X[:,[1:15;17:31]]
    result=sps_redistribute(auto_test_spin,Y)
    @test result.images≈X
    @test sum(result.counts)==1
    @test maximum(first(result.after))≈1
    @test sps_redistribute(auto_test_spin,X[:,[1;1:31]]).images≈X
    @test_throws ArgumentError sps_redistribute(auto_test_spin,X.*0)
    @test_throws ArgumentError sps_redistribute(auto_test_spin,X[:,[1,1]])
    @test_throws ArgumentError sps_minima(auto_test_spin,X[:,1:1])
    @test_throws ArgumentError sps_minima(auto_test_spin,Vector{Float64}[])
    set_precision(Float32)
    try
        @test size(sps_redistribute(auto_test_spin,Y).images)==size(X)
        @test mm.Float[]==Float32
        @test_throws ArgumentError sps_redistribute(auto_test_spin,X.*0)
        @test mm.Float[]==Float32
    finally
        set_precision(Float64)
    end
    minima=sps_minima(auto_test_spin,X[:,[1,16,31,16,1]])
    @test minima.valleys==[2]
    @test length(minima.nodes)==2
    @test all(t->t.recovered,first(minima.nodes).tests)
    # A known direction strictly outside the original two-column window.
    function three_sites()
        a=Sim(CubicMesh(nx=3);driver="SD",save_data=false)
        set_mu_s(a,mu_B)
        add_anis(a,meV;axis=(1,0,0))
        add_anis(a,-0.5meV;axis=(0,0,1))
        init_m0(a,(1.,0,0))
        a
    end
    three=mm._auto_context(three_sites)
    x3=copy(three.b.evaluator.spin)
    narrow=mm._auto_modes(three,x3,2)
    q3=[0.,0.,1.,0.,0.,0.,0.,0.,0.]
    wide,tracked,span=mm._auto_track(three,x3,q3,narrow,1,0)
    @test length(wide.eigenvalues)==6
    @test tracked.overlap>0.999
    @test span>0.999
    @test first(three.events).kind==:expand
    @test mm._auto_translation(three,x3,q3).span==0
    translated=mm._auto_translation(three,[1.,0,0,0,1,0,0,0,1],
                         normalize([0.,0,0,1,0,-1,0,0,0]))
    @test translated.span≈1
    @test translated.components[1]≈1
    @test mm._auto_match(three,[(spin=x3,energy=0.)],x3,meV)===nothing
    for micro in (false,true)
        f=()->auto_test_spin(;micro)
        s=mm._auto_context(f)
        x=X[:,1]
        h=mm._auto_modes(s,x)
        @test length(mm._auto_seeds(h,s.b.active_cpu))>=4
        r=mm._auto_escape(s,x,h,h.eigenvectors[:,1])
        @test r.status==:negative
        @test last(r.history).fresh
        @test mm._auto_escape(s,x,h,h.eigenvectors[:,1];limit=3,allow_fork=false).fork===nothing
        @test all(t->t.fresh || isnothing(t.selected),r.history)
        mix=mm._auto_escape(s,x,h,normalize(h.eigenvectors*[1.,1.]);combo=true,limit=2)
        @test abs(dot(normalize(mix.x[2:3]),[1.,0.]))≈sqrt(.5) atol=.005
        path=sps_refine_band(f,X)
        @test path.status==:verified
        @test path.path.forward_barrier/meV≈1 atol=1e-6
        mktempdir() do out
            network=auto_sps(f,x;toward=X[:,2],output_folder=joinpath(out,"results"),on_update=_ -> false)
            priority=only(filter(t->t.kind==:prioritize,network.events))
            trial=first(network.attempts)
            @test trial.seed.i==priority.mode && trial.seed.j==0 && trial.sign==priority.direction
            @test dot(trial.sign*h.eigenvectors[:,trial.seed.i],X[:,2])>0
            @test isfile(joinpath(out,"results","network.jls"))
            isempty(network.edges) && println(last(network.attempts))
            @test length(network.edges)==1
            @test length(network.nodes)==2
            @test first(network.edges).forward_barrier/meV≈1 atol=1e-6
            @test first(network.edges).path.saddle.negative_mode_count==1
            @test first(network.edges).path.climbing_converged
            @test_throws ArgumentError auto_sps(f,x;output_folder=joinpath(out,"results"))
        end
    end
    full=auto_sps(auto_test_spin,X[:,1])
    @test length(full.nodes)==2
    @test length(full.edges)==2
    @test any(t->get(t,:id,0)==2,full.attempts)
    @test any(t->haskey(t,:seed) && t.seed.j!=0,full.attempts)
    @test all(e->e.from!=e.to && e.path.saddle.first_order,full.edges)
    @test all(e->abs(e.forward_barrier-e.reverse_barrier)<1e-8meV,full.edges)
end

@testset "Single-minimum SPS without a supplied path" begin
    set_backend("CPU")
    set_precision(Float64)
    for create in (auto_test_spin, () -> auto_test_spin(micro=true))
        x = [1., 0., 0.]
        net = sps_saddles(create, x)
        @test x == [1., 0., 0.]
        @test length(net.nodes) == 2
        @test length(net.edges) == 2
        @test all(t -> t.status != :unresolved, net.attempts)
        @test Set(t.sign for t in net.attempts) == Set([-1, 1])
        @test any(t -> t.seed.j > 0, net.attempts)
        @test net.statistics.hvp_probes > 0
        @test dot(net.edges[1].path.saddle.spin, net.edges[2].path.saddle.spin) ≈ -1 atol=1e-5
        for e in net.edges
            p = e.path
            k = p.saddle_index
            @test e.from == 1 && e.to == 2
            @test e.forward_barrier/meV ≈ 1 atol=1e-6
            @test e.reverse_barrier/meV ≈ 1 atol=1e-6
            @test p.kind == :descent && p.valid
            @test p.saddle.first_order && p.saddle.negative_mode_count == 1
            @test p.images[:, k] == p.saddle.spin
            @test k == argmax(p.energies)
            @test all(diff(p.energies[1:k]) .>= -1e-12meV)
            @test all(diff(p.energies[k:end]) .<= 1e-12meV)
            @test all(diff(p.reaction_coordinate) .> 0)
            @test p.reaction_coordinate[[1,end]] == [0., 1.]
            @test p.images[:,1] ≈ x atol=1e-5
            @test p.images[:,end] ≈ -x atol=1e-5
        end
        @test_throws DimensionMismatch sps_saddles(create, hcat(x, -x))
        @test sps_c4_groups(net, create().mesh) == [[1], [2]]
        @test_throws ArgumentError sps_c4_groups(net, CubicMesh(nx=2, ny=1))
        @test_throws DimensionMismatch sps_c4_groups(net, CubicMesh(nx=2, ny=2))
    end
end

@testset "Quarter turns of a completed SPS network" begin
    mesh = CubicMesh(nx=2, ny=2)
    up = repeat([0., 0., 1.], 4)
    a, b = copy(up), copy(up)
    a[1:3] .= (1., 0., 0.)
    b[4:6] .= (0., 1., 0.)
    turn(x) = MicroMagnetic._sps_quarter_turn(x, mesh)
    @test turn(a) == b
    @test turn(turn(turn(b))) == a
    nodes = NamedTuple[(spin=x,) for x in (up, -up, a, b)]
    transition(from, to, x, r=meV) = (; from, to, path=(saddle=(spin=x,),),
                                       forward_barrier=meV, reverse_barrier=r)
    edges = NamedTuple[transition(1,2,a), transition(1,2,b),
                       transition(1,3,a), transition(1,4,b),
                       transition(1,2,b,2meV), transition(3,2,b)]
    net = SPSNetwork(nodes, edges, NamedTuple[], NamedTuple[],
                     energy_adapter(auto_test_spin()).scale, (;))
    @test sps_c4_groups(net, mesh) == [[1,2], [3,4], [5], [6]]
    @test isequal(net.nodes[3].spin, a) && net.edges[1].path.saddle.spin == a
end
