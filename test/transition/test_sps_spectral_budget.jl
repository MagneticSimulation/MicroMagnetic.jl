using MicroMagnetic,Test,LinearAlgebra,Random
@testset "Spectral workspace growth retains unaccepted seeds" begin
    create=()->micro_hessian_fixture()
    backend=MicroMagnetic._TransitionBackend(create)
    spin=Array(backend.evaluator.spin);scale=energy_adapter(backend.evaluator).scale
    failed=Ref{Any}(nothing)
    @test_throws ErrorException MicroMagnetic._compute_hessian_modes(backend,spin;
        n_modes=2,krylov_dimension=2,maximum_restarts=1,
        residual_tolerance=1e-10*scale.joules,relative_residual_tolerance=1e-8,
        breakdown_tolerance=1e-12*scale.joules,on_unconverged=m->(failed[]=m))
    @test !isnothing(failed[])
    @test !failed[].converged[end]
    @test size(failed[].eigenvectors,1)==length(spin)
    @test failed[].residuals[end]>1e-10*scale.joules
    o=SPSOptions(n_modes=2,krylov_dimension=2,maximum_krylov_dimension=12,
        maximum_restarts=1,eig_atol=1e-10,eig_rtol=1e-8)
    adaptive=MicroMagnetic._sps_modes(backend,spin,scale,o)
    full=MicroMagnetic._compute_hessian_modes(backend,spin;n_modes=2,krylov_dimension=12,
        maximum_restarts=2,residual_tolerance=1e-10*scale.joules,
        relative_residual_tolerance=1e-8,breakdown_tolerance=1e-12*scale.joules)
    @test all(adaptive.converged)
    @test adaptive.eigenvalues/scale.joules≈full.eigenvalues/scale.joules atol=1e-8 rtol=1e-8
    @test all(adaptive.residuals .<= (o.eig_atol*scale.joules .+ o.eig_rtol*abs.(adaptive.eigenvalues)))
end

@testset "CPU orthogonalization has bounded temporary allocation" begin
    rng=Random.MersenneTwister(76)
    Q=Matrix(qr(randn(rng,2048,24)).Q)[:,1:24]
    original=randn(rng,2048);v=copy(original)
    MicroMagnetic._orthogonalize_columns!(v,Q,24)
    @test norm(Q'*v)<1e-11
    @test norm(v-(original-Q*(Q'*original)))<1e-10
    allocated=@allocated MicroMagnetic._orthogonalize_columns!(v,Q,24)
    @test allocated<100000
end
