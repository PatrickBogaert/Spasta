# Models : gaussV - Gaussian (squared exponential) variogram model

""" 
    va=gaussV(d,v,r)

Gaussian (squared exponential) variogram model. This model is valid in 
an Euclidean space of any dimension.

### Arguments and returns

* d : scalar/vector/array -- distances for which the variogram values are sought
* v : scalar -- variance of the model
* r : scalar -- range of the model
* va : scalar/vector/array -- variogram values at distances d 

The function operates on scalar, vector and array of any dimensions for 
d and will return va of same dimensions.

As this model is infinitely differentiable, it can yield poorly conditioned 
covariance matrix. As a regularization trick, consider combining it with 
a small amount of nugget effect (see the `nugV()` function). 

### Examples

* Draw the variogram for v=r=1 :

```julia-repl
julia> d=collect(0:0.05:2); va=gaussV(d,1,1); 
       using Plots; h=plot(d,va); display(h);
```

### Dates & authors

* Modified April 23, 2026 -- Created February 27, 2026
* Patrick Bogaert

""" 
function gaussV(d,v,r)

    ### Do unit testing

    d=UT_modelCV("gaussV",d,[],r,[])

    ### Compute values 
    
    va=v*(1 .- exp.(-(sqrt(3)*d/r).^2))

    return va
end
