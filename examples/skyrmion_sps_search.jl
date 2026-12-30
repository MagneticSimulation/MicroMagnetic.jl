# Müller et al., Phys. Rev. Lett. 121, 197202 (2018), Fig. 2
using MicroMagnetic
using LinearAlgebra
BLAS.set_num_threads(1)

const N = 40
const J = 1.0meV
const D = 0.45J
const Bz = 0.8D^2 / (mu_B * J)

function model()
    mesh = CubicMesh(nx=N, ny=N, nz=1, pbc="open")
    sim = Sim(mesh; driver="SD", save_data=false)
    set_mu_s(sim, mu_B)
    add_exch(sim, J)
    add_dmi(sim, D)
    add_zeeman(sim, (0, 0, Bz))
    return sim
end

function m0(i, j, k, dx, dy, dz)
    x, y = i - (N+1)/2, j - (N+1)/2
    r = hypot(x, y)
    theta = pi * max(1 - r/8, 0)
    a = sin(theta) / max(r, eps())
    return (a*y, -a*x, cos(theta))
end

sim = model()
init_m0(sim, m0)

net = sps_saddles(model, sim.spin)

# Compare the completed paths under the rotations of this square sample.
groups = sps_c4_groups(net, sim.mesh)
paths = [net.edges[first(g)] for g in groups]
for (g, edge) in zip(groups, paths)
    E = edge.forward_barrier / meV
    println("Edges $g, barrier = $(round(E; digits=5)) meV")
end
