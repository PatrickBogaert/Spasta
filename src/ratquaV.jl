# Models : ratquaV - rational quadratic variogram model

""" 
    va=ratquaV(d,v,r,k)

Rational quadratic variogram model. This model is valid in an Euclidean 
space of any dimension.

### Arguments and returns

* d : scalar/vector/array -- distances for which the variogram values are sought
* v : scalar -- variance of the model
* r : scalar -- range of the model
* k : scalar -- scaling of the model (with k>0)
* va : scalar/vector/array -- variogram values at distances d 

The function operates on scalar, vector and array of any dimensions for 
d and will return va of same dimensions.

Note that choosing k=1 yields the Cauchy variogram model, while choosing 
k-->Inf yields the Gaussian variogram model. 

### Examples

* Draw the variogram for v=r=k=1 :

```julia-repl
julia> d=collect(0:0.05:2); va=ratquaV(d,1,1,1); 
       using Plots; h=plot(d,va); display(h);
```

### Dates & authors

* Modified April 23, 2026 -- Created March 15, 2026
* Patrick Bogaert

""" 
function ratquaV(d,v,r,k)
    
    ### Do unit testing

    d=UT_modelCV("ratquaV",d,[],r,k)

    ### Compute values 

    va=v*(1 .-( 1 .+ (((d/r).^2)/(2*k))).^(-k))

    return va
end
