# Models : maternC - Matérn covariogram model

""" 
    co=maternC(d,v,r,k)

Matérn covariogram model. This model is valid in an Euclidean space of any dimension.

### Arguments and returns

* d : scalar/vector/array -- distances for which the covariogram values are sought
* v : scalar -- variance of the model
* r : scalar -- range of the model
* k : scalar -- smoothness of the model (with k>0)
* co : scalar/vector/array -- covariogram values at distances d 

The function operates on scalar, vector and array of any dimensions for 
d and will return co of same dimensions.

Note that choosing k=0.5 yields the exponential (continuous but non differentiable)
covariogram model, while choosing k-->Inf yields the Gaussian (infinitely differentiable)
covariogram model. 

### Examples

* Draw the covariogram for v=r=k=1 :

```julia-repl
julia> d=collect(0:0.05:2); co=maternC(d,1,1,1); 
       using Plots; h=plot(d,co); display(h);
```

### Dates & authors

* Modified April 23, 2026 -- Created February 27, 2026
* Patrick Bogaert

""" 
function maternC(d,v,r,k)

    ### Do unit testing

    d=UT_modelCV("maternC",d,[],r,k)

    ### Compute values 

    k=Float64(k)
    co=v*((2^(1-k))/gamma(k)).*(sqrt(2*k)*(d/r)).^k .* besselk.(k,sqrt(2*k)*(d/r))
    co[iszero.(d)].=v

    return co
end

