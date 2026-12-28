# API -- NEB & Transition Paths

```@meta
CurrentModule = MicroMagnetic
```

## Automatic saddle-point search
```@docs
sps_saddles
sps_c4_groups
SPSNetwork
auto_sps
sps_minima
sps_redistribute
sps_refine_band
```

## Saddle-point search and transition paths
```@docs
HessianModes
SaddlePoint
TransitionPath
TransitionResult
SPSOptions
SPSEigenOptions
SPSAdaptiveOptions
SPSResult
compute_hessian_modes
find_saddle
find_transitions
relax_transition
GNEB
relax_gneb!
set_climbing_image!
set_image_type!
gneb_images
plot_transition_paths
```

## Energy minimization
```@docs
EnergyScale
EnergyAdapter
energy_adapter
energy_gradient
OptimizationReport
```
