import SHA
import Serialization

function _sps_atomic_serialize(path,value)
    mkpath(dirname(abspath(path)))
    temporary=path*".tmp"
    open(temporary,"w") do io
        Serialization.serialize(io,value)
    end
    Base.Filesystem.rename(temporary,path)
    return path
end

function _sps_checkpoint_identity(adapter,minimum,initial_mode,o,direction;eigen_options=SPSEigenOptions())
    return (schema=2,eigen_options=Tuple(getfield(eigen_options,k) for k in fieldnames(SPSEigenOptions)),model=_sps_model_provenance(adapter,minimum)["model_sha256"],
        source=_sps_source_provenance()["source_sha256"],julia=string(VERSION),
        minimum=_sps_fingerprint_value(minimum),seed=_sps_fingerprint_value(initial_mode),
        direction=direction,scale=adapter.scale.joules,
        options=Tuple(k==:energy_scale ? (adapter.scale.joules,adapter.scale.source) : getfield(o,k)
                      for k in fieldnames(SPSOptions)))
end

# Fingerprints describe static coefficients, geometry and fixed spins. Mutable
# evaluator work arrays must not change model identity after a field evaluation.
function _sps_fingerprint_value(x::AbstractArray)
    values=Array(x)
    isbitstype(eltype(values)) || throw(ArgumentError("Unsupported model coefficient array"))
    return (type=string(eltype(values)),size=size(values),
            sha256=bytes2hex(SHA.sha256(reinterpret(UInt8,vec(values)))))
end
_sps_fingerprint_value(x::Union{Number,AbstractString,Symbol})=x
_sps_fingerprint_value(x::Tuple)=map(_sps_fingerprint_value,x)

function _sps_model_provenance(adapter,spin)
    sim=adapter.sim
    mesh=[(field=string(k),value=_sps_fingerprint_value(getfield(sim.mesh,k)))
          for k in fieldnames(typeof(sim.mesh)) if k != :layout_version]
    interactions=map(sim.interactions) do interaction
        # Ignore work buffers and derived stencil caches. Static Zeeman and
        # DMI coefficients live in their component arrays on current meshes.
        excluded = (:field, :energy, :name, :ft, :H_repr, :time_fx, :time_fy, :time_fz,
                    :pair_Ax, :pair_Ay, :pair_Az, :pair_Dx, :pair_Dy, :pair_Dz, :Dcls,
                    :stencil_layout, :m_pad, :M_pad, :h_pad, :m_plan, :h_plan)
        (type=string(typeof(interaction)),coefficients=[
            (field=string(k),value=_sps_fingerprint_value(getfield(interaction,k)))
            for k in fieldnames(typeof(interaction)) if !(k in excluded)])
    end
    fixed=Float64[spin[j] for i in eachindex(adapter.active) if !adapter.active[i] for j in 3i-2:3i]
    descriptor=(simulation=string(typeof(sim)),mesh_type=string(typeof(sim.mesh)),mesh=mesh,
        magnetic_weights=_sps_fingerprint_value(adapter.weights),
        pins=_sps_fingerprint_value(Vector{Bool}(sim.pins)),fixed_spins=_sps_fingerprint_value(fixed),
        interactions=interactions)
    return Dict("descriptor"=>descriptor,"model_sha256"=>bytes2hex(SHA.sha256(JSON.json(descriptor))))
end

const _SPS_LOADED_SOURCE_PROVENANCE=Ref{Any}(nothing)

function _sps_read_source_provenance()
    root=normpath(joinpath(@__DIR__,".."))
    entries=Pair{String,String}[]
    for (directory,_,files) in walkdir(root),name in sort(files)
        endswith(name,".jl") || continue
        path=joinpath(directory,name)
        push!(entries,replace(relpath(path,root),'\\'=>'/')=>bytes2hex(SHA.sha256(read(path))))
    end
    for name in ("Project.toml","Manifest.toml","ext/CUDAExt.jl","ext/sps_cuda.jl")
        path=joinpath(root,"..",name)
        isfile(path) && push!(entries,"../"*name=>bytes2hex(SHA.sha256(read(path))))
    end
    sort!(entries;by=first)
    return Dict("files"=>Dict(entries),"source_sha256"=>bytes2hex(SHA.sha256(JSON.json(entries))),
                "julia_version"=>string(VERSION),"word_size"=>Sys.WORD_SIZE)
end

function _sps_source_provenance()
    isnothing(_SPS_LOADED_SOURCE_PROVENANCE[]) &&
        (_SPS_LOADED_SOURCE_PROVENANCE[]=_sps_read_source_provenance())
    return deepcopy(_SPS_LOADED_SOURCE_PROVENANCE[])
end
