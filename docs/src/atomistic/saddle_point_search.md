```@meta
ShareDefaultModule = true
```

# Saddle-point search (SPS)

Starting from a single skyrmion, we use saddle-point search (SPS) to find
out how it can disappear or split into two. We use the model in Fig. 2 of
[Müller *et al.*, Phys. Rev. Lett. **121**, 197202 (2018)](https://doi.org/10.1103/PhysRevLett.121.197202).

!!! note "Simulation parameters"
    | Parameter | Value |
    | :----: | :----: |
    | Lattice | $40 \times 40 \times 1$ with open boundaries |
    | Magnetic moment | $\mu_s = \mu_B$ |
    | Exchange constant | $J = 1\,\mathrm{meV}$ |
    | Bulk DMI | $D/J = 0.45$ |
    | External field | $B_z = 0.8 D^2/(\mu_s J)$ |

## Model and initial state

We use a square lattice with nearest-neighbour exchange, bulk DMI and a
magnetic field along $+z$. The search calls `model()` whenever it needs a
fresh simulation with the same interactions.

````@example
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
nothing #hide
````

We place a Bloch skyrmion at the centre of the sample. The polar angle
decreases linearly from $\pi$ at the core to zero at a radius of eight
lattice spacings. The skyrmion is free to change size during relaxation.

````@example
function m0(i, j, k, dx, dy, dz)
    x, y = i - (N+1)/2, j - (N+1)/2
    r = hypot(x, y)
    theta = pi * max(1 - r/8, 0)
    a = sin(theta) / max(r, eps())
    return (a*y, -a*x, cos(theta))
end

using Logging #hide
with_logger(NullLogger()) do #hide
global sim #hide
sim = model()
init_m0(sim, m0)
end #hide
nothing #hide
````

## Finding the saddle points

Pass the function `model` and the initial spin configuration to
`sps_saddles`. The search relaxes the skyrmion and tries both signs of the
lowest Hessian modes and a few linear combinations of them. As the spins
move, SPS updates the search direction. Once the curvature turns negative,
SPS reverses the component of the force along this direction.

```julia
net = sps_saddles(model, sim.spin)
```

At each candidate saddle, SPS checks that the Hessian has exactly one
negative eigenvalue. It then displaces the spins in both directions along
the unstable mode and relaxes them. One branch must return to the initial
skyrmion. The other gives the final state.

## Escape, collapse and duplication

The field is perpendicular to the sample, so a quarter turn of the square
lattice leaves the energy unchanged. We use `sps_c4_groups` to compare the
initial state, saddle and final state under the same rotation. We keep
one representative of each group in `paths`.

```julia
groups = sps_c4_groups(net, sim.mesh)
paths = [net.edges[first(g)] for g in groups]
for (g, edge) in zip(groups, paths)
    E = edge.forward_barrier / meV
    println("Edges $g, barrier = $(round(E; digits=5)) meV")
end
```

The seven saddle points fall into three groups. The mode numbers below
refer to the trials that found each saddle in this run.

| Mechanism | Initial modes in this run | Saddle points | Barrier (meV) |
| :--- | :---: | :---: | ---: |
| Escape | 1 and 2 | 4 | 4.270 |
| Collapse | 3 | 1 | 4.784 |
| Duplication | 4 | 2 | 6.555 |

The skyrmion can leave through any of the four edges or shrink at the
centre. Both processes end in the same state. In the third path, the
skyrmion stretches along either diagonal and splits into two.

![Saddle points (top) and final states (bottom) for the three transitions](assets/sps_states.png)

The curves join the two downhill trajectories at each saddle point (dot).
Energies are relative to the relaxed skyrmion. We show one path for each
mechanism.

![Energy along the escape, collapse and duplication paths](assets/sps_barriers.png)

## Inspecting a path

For each `edge` in `paths`, `edge.path.images` stores one spin configuration
per column. The saddle is at `edge.path.saddle_index` and the final minimum is
`net.nodes[edge.to].spin`. The forward barrier is the energy difference between
the saddle and the initial minimum, in joules.

`net.attempts` records the starting modes and the outcome of each trial.
Of the 28 trials here, two repeated a saddle, four reached a saddle with
two negative modes and 15 did not converge. A finite search can miss other
transitions.
