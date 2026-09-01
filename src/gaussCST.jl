# Models : gaussCST - Gaussian (squared exponential) space-time covariogram model

""" 
    co=gaussCST(ds,dt,v,rs,rt)

Gaussian (squared exponential) space-time covariogram model. This model is valid 
in an Euclidean space of any dimension. The model is space-time separable but
is proposed here similarly to a non-separable space-time model for illustration 
purposes only.

### Arguments and returns

* ds : scalar/vector/array -- spatial distances for which covariogram values are sought
* dt : scalar/vector/array -- time increment for which covariogram values are sought
* v : scalar -- variance of the model
* rs : scalar -- spatial range of the model
* rt : scalar -- temporal range of the model
* co : scalar/vector/array -- covariogram values at distances (ds,dt)

The function operates on scalar, vector and array of any dimensions for 
ds,dt (that are non-negative valued and must have same sizes) and will 
return co with same dimensions.

As this model is infinitely differentiable, it can yield poorly conditioned 
covariance matrix. As a regularization trick, consider combining it with 
a small amount of space-time nugget effect (see the `nugCST()` function). 

### Examples

* Draw the covariogram on a regular grid when v=rs=rt=1:
```julia-repl
julia> ds=collect(0:0.02:1); dt=collect(0:0.02:1); 
       (D,Ds,Dt)=grid2D(ds,dt); Co=gaussCST(Ds,Dt,1,1,1); 
       using Plots; h=heatmap(ds,dt,Co;xlabel="ds",ylabel="dt");
       display(h);
```

### Dates & authors

* Modified July 02, 2026 -- Created July 01, 2026
* Patrick Bogaert

""" 
function gaussCST(ds,dt,v,rs,rt)

    co=v*gaussC(ds,1,rs).*gaussC(dt,1,rt)

    return co
end
