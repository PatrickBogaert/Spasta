# Models : maternV - Matérn variogram model

""" 
    va=maternV(d,v,r,k)

Matérn variogram model. This model is valid in an Euclidean space of any dimension.

### Arguments and returns

* d : scalar/vector/array -- distances for which the variogram values are sought
* v : scalar -- variance of the model
* r : scalar -- range of the model
* k : scalar -- smoothness of the model (with k>0)
* va : scalar/vector/array -- variogram values at distances d 

The function operates on scalar, vector and array of any dimensions for 
d and will return va of same dimensions.

Note that choosing k=0.5 yields the exponential (continuous but non differentiable)
variogram model, while choosing k-->Inf yields the Gaussian (infinitely differentiable)
variogram model. 

### Examples

* Draw the variogram for v=r=k=1 :

```julia-repl
julia> d=collect(0:0.05:2); va=maternV(d,1,1,1); 
       using Plots; h=plot(d,va); display(h);
```

### Dates & authors

* Modified April 23, 2026 -- Created February 27, 2026
* Patrick Bogaert

""" 
function maternV(d,v,r,k)

    ### Do unit testing

    d=UT_modelCV("maternV",d,[],r,k)

    ### Compute values 

    k=Float64(k)
    va=v*(1 .- ((2^(1-k))/gamma(k)).*(sqrt(2*k)*(d./r)).^k .* besselk.(k,sqrt(2*k)*(d/r)))
    va[iszero.(d)].=0

    return va
end

