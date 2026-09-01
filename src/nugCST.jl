# Models : nugCST - nugget effect space-time covariogram model

""" 
    co=nugCST(ds,dt,v)

Nugget effect space-time covariogram model. This model is valid in an Euclidean 
space of any dimension. The model is space-time separable but is proposed here 
similarly to a non-separable space-time model for illustration purposes only.

### Arguments and returns

* ds : scalar/vector/array -- spatial distances for which covariogram values are sought
* dt : scalar/vector/array -- time increment for which covariogram values are sought
* v : scalar -- variance of the model
* co : scalar/vector/array -- covariogram values at distances (ds,dt)

The function operates on scalar, vector and array of any dimensions for 
ds,dt (that are non-negative valued and must have same sizes) and will 
return co with same dimensions.

### Examples

* Draw the covariogram on a regular grid when v=1:
```julia-repl
julia> ds=collect(0:0.02:1); dt=collect(0:0.02:1); 
       (D,Ds,Dt)=grid2D(ds,dt); Co=nugCST(Ds,Dt,1); 
       using Plots; h=heatmap(ds,dt,Co;xlabel="ds",ylabel="dt");
       display(h);
```

### Dates & authors

* Modified July 02, 2026 -- Created July 01, 2026
* Patrick Bogaert

""" 
function nugCST(ds,dt,v)

    co=v*nugC(ds,1).*nugC(dt,1)

    return co
end