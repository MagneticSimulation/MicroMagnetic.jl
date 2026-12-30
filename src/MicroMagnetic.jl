#__precompile__()
module MicroMagnetic

using Printf
using KernelAbstractions

using TimerOutputs
const timer = TimerOutput()

function reset_timer()
    return reset_timer!(timer)
end
export reset_timer

const Float = Ref(Float64)

# Number of Sims created so far (Sim() factory + MonteCarlo()). `set_precision`/
# `set_backend` are constructor-time defaults that only affect Sims created
# afterwards; this counter lets them warn when older Sims are around.
const _n_sims = Ref(0)

using SparseArrays
using SparseArrays: AbstractSparseMatrixCSC

# Host-assembled matrices are moved to the backend where `like` lives through
# these hooks: package extensions (e.g. CUDAExt) add methods for their array
# types; the CPU fallbacks are no-ops ("backend follows the data").
to_sparse_csc(like::AbstractArray, A::AbstractSparseMatrixCSC) = A
to_sparse_csr(like::AbstractArray, A::AbstractSparseMatrixCSC) = A
to_dense_matrix(like::AbstractArray, A::AbstractMatrix) = A

"""
    set_precision(x::Type{<:AbstractFloat}=Float64)

Set the precision for MicroMagnetic simulations.

This function allows you to specify the precision of floating-point numbers to be used in MicroMagnetic simulations.
By default, it sets the precision to `Float64`. If single-precision computation is required, you can specify `Float32`.
The allowed values are `Float64`, `Float32` and `AbstractFloat`; the last one enables
the symbolic mode required by the eigenvalue analysis (see the eigenmodes page).

Symbolic modes:
- `AbstractFloat` — unbounded-tag symbolic dual numbers (`Epsilon`/`FlatTerm`),
  required by the dense `build_matrix`.
- `SFlat{CAP}` (e.g. `SFlat{16}`) — fixed-capacity isbits symbolic dual numbers
  with the same semantics but O(1) storage per scalar; used by the matrix-free
  `build_matrix(sim; matrixfree=true)` operator. The bare `SFlat` alias selects
  the default capacity 16.

!!! note "Call before creating Sims"
    `set_precision` is a constructor-time default: it only affects simulations created
    afterwards, and Sims that already exist keep the precision they were created with.

# Example
```julia
set_precision(Float32)
```
"""
function set_precision(x::Type{<:AbstractFloat}=Float64)
    if x === Float64 || x === Float32 || x === AbstractFloat
        Float[] = x
    elseif x === SFlat
        Float[] = SFlat{16}
    elseif x <: SFlat
        Float[] = x
    else
        error("`set_precision` only accepts `Float64`, `Float32`, `AbstractFloat` or `SFlat{CAP}` (got $x). Use `AbstractFloat` for the unbounded symbolic mode required by the dense eigenvalue analysis, or `SFlat{16}` for the fixed-capacity matrix-free mode.")
    end
    if _n_sims[] > 0
        @warn "There are $(_n_sims[]) existing Sim(s); this setting only affects Sims created afterwards."
    end
    return Float[]
end
export set_precision

Base.@deprecate set_float(x::Type{<:AbstractFloat}=Float64) set_precision(x)

const groupsize = Ref(512)
function set_groupsize(x)
    return groupsize[] = x
end
export set_groupsize

macro set_backend(platform)
    return esc(quote
                   if Base.find_package($(QuoteNode(platform))) !== nothing
                       using $(Symbol(platform))
                   end
               end)
end

const default_backend = Backend[CPU()]
const all_backends = Backend[CPU(), CPU(), CPU(), CPU()]

export set_backend
@doc raw"""

    set_backend(backend="cuda")

Set the backend of MicroMagnetic. This function allows you to specify the backend for MicroMagnetic simulations. 

The available options and their corresponding hardware and backends are shown below:

| Option                 | Hardware            | Backend                  |
| :--------------------- | :------------------ | :------------------------ |
| "cpu"                  | CPU                 | `KernelAbstractions.CPU()` |
| "cuda" or "nvidia"     | NVIDIA GPU          | `CUDA.CUDABackend()`     |
| "amd" or "roc"         | AMD GPU             | `AMDGPU.ROCBackend()`    |
| "oneAPI" or "intel"    | Intel GPU           | `oneAPI.oneAPIBackend()` |
| "metal" or "apple"     | Apple GPU           | `Metal.MetalBackend()`   |

# Examples

To set the backend to use CUDA (NVIDIA GPU):

```julia
using MicroMagnetic
using CUDA
```

To set the backend to use the CPU/CUDA:
```
set_backend("cpu")
set_backend("cuda")
```

!!! note "Call before creating Sims"
    Like `set_precision`, `set_backend` is a constructor-time default: it decides where
    buffers of simulations created afterwards are allocated. Sims that already exist
    keep the backend their data lives on.
"""
function set_backend(backend="cuda")
    if _n_sims[] > 0
        @warn "There are $(_n_sims[]) existing Sim(s); this setting only affects Sims created afterwards."
    end
    backend_names = ["CUDA", "AMDGPU", "oneAPI", "Metal"]
    card_id = 0
    x = lowercase(backend)
    if x == "cuda" || x == "nvidia"
        card_id = 1
    elseif x == "amd" || x == "roc" || x == "amdgpu"
        card_id = 2
    elseif x == "oneapi" || x == "intel"
        card_id = 3
    elseif x == "metal" || x == "apple"
        card_id = 4
    end

    if card_id > 0
        default_backend[] = all_backends[card_id]
        backend_name = backend_names[card_id]
        if Base.find_package(backend_name) === nothing
            @info(@sprintf("Please install %s.jl!", backend_name))
            return false
        end

        if default_backend[] == CPU()
            @info(@sprintf("Please import %s!", backend_name))
            return false
        end
    else
        default_backend[] = CPU()
    end

    @info(@sprintf("Switch the backend to %s", default_backend[]))
    return true
end

# A global reference to control verbose logging
# Verbose is a Ref that holds a Boolean value indicating whether verbose logging is enabled
const Verbose = Ref(false)

"""
    set_verbose(verbose::Bool=false)

Sets the global verbosity level for logging.

# Arguments
- `verbose::Bool`: If true, enables verbose logging; if false, disables it. Default is false.

# Example
```julia
set_verbose(true)  # Enables verbose logging
set_verbose(false) # Disables verbose logging
```
"""
function set_verbose(verbose::Bool=true)
    return Verbose[] = verbose
end
export set_verbose

function kernel_array(a::Array)
    A = KernelAbstractions.zeros(default_backend[], eltype(a), size(a))
    copyto!(A, a)
    return A
end

function create_zeros(dims...)
    T = Float[]
    return KernelAbstractions.zeros(default_backend[], T, dims)
end

function create_zeros(::Type{T}, dims...) where {T}
    return KernelAbstractions.zeros(default_backend[], T, dims)
end

function create_ones(::Type{T}, dims...) where {T}
    return KernelAbstractions.ones(default_backend[], T, dims)
end

export @using_gpu
macro using_gpu()
    return quote
        try
            using CUDA
        catch
        end
        try
            using AMDGPU
        catch
        end
        try
            using oneAPI
        catch
        end
        try
            using Metal
        catch
        end
    end
end

function ovf2png end
function plot_m end
function plot_ts end
function plot_hysteresis end
function ovf2movie end

export ovf2png, plot_m, plot_ts, plot_hysteresis, ovf2movie
export compute_magnetic_phase, compute_phase, defocus_image, LTEM

include("server.jl")
include("const.jl")
include("micro/mesh.jl")
include("fem/mesh.jl")
include("head.jl")
include("util.jl")
include("csg.jl")
include("fill.jl")
include("driver.jl")
include("sd.jl")
include("llg/llg.jl")
include("llg/illg.jl")
include("llg/llg_cayley.jl")
include("micro/stencil.jl")
include("micro/kernels.jl")
include("micro/field.jl")
include("micro/demag.jl")
include("micro/demag_direct.jl")
include("micro/demag_pbc3d.jl")
include("micro/demag_pbc2d.jl")
include("micro/demag_pbc1d.jl")
include("micro/demagc.jl")
include("micro/add_field.jl")
include("fem/sim.jl")
include("fem/util.jl")
include("fem/demag.jl")
include("fem/field.jl")
include("params.jl")
include("init.jl")
include("integrator/heun.jl")
include("integrator/rk.jl")
include("integrator/rk_cayley.jl")
include("integrator/adaptive_rk.jl")
include("integrator/adaptive_rk_steps.jl")
include("integrator/dopri5_cayley.jl")
include("integrator/gpsm.jl")
include("fileio.jl")
include("sim.jl")
include("sim_with.jl")
include("ovf2.jl")
include("vtk.jl")
include("voronoi.jl")

include("atomistic/mesh.jl")
include("atomistic/head.jl")
include("atomistic/field.jl")
include("atomistic/sim.jl")
include("atomistic/kernels.jl")
include("atomistic/demag.jl")

include("mc/kernels.jl")
include("mc/mc_helper.jl")
include("mc/mc.jl")

include("optimization/energy.jl")
include("neb/neb.jl")
include("neb/math.jl")
include("neb/neb_kernels.jl")
include("neb/energy_relax.jl")

include("eigen/util.jl")
include("eigen/eigen.jl")

include("transition/hessian.jl")
include("transition/block_modes.jl")
include("transition/symmetry.jl")
include("transition/solvers.jl")
include("transition/minimum_mode.jl")
include("transition/spirit.jl")
include("transition/adaptive_mmf.jl")
include("transition/gneb.jl")
include("transition/transition.jl")
include("transition/native_workflow.jl")
include("transition/auto_spectrum.jl")
include("transition/auto_minima.jl")
include("transition/auto_band.jl")
include("transition/auto_network.jl")
include("transition/saddle_search.jl")

include("tools/rotation.jl")
include("tools/projection.jl")
include("tools/topology.jl")
include("tools/ltem.jl")
include("adjoint/Adjoint.jl")
include("amr/AMR.jl")
include("precompile.jl")

function __init__()
    # Capture the loaded version once; edits made during a long calculation
    # must not silently relabel its output as a newer implementation.
    _SPS_LOADED_SOURCE_PROVENANCE[]=_sps_read_source_provenance()
end

end #module
