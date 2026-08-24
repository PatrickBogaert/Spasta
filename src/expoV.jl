# Models : expoV - exponential variogram model

""" 
    va=expoV(d,v,r)

Exponential variogram model. This model is valid in an Euclidean space of any dimension.

### Arguments and returns

* d : scalar/vector/array -- distances for which the variogram values are sought
* v : scalar -- variance of the model
* r : scalar -- range of the model
* va : scalar/vector/array -- variogram values at distances d 

The function operates on scalar, vector and array of any dimensions for 
d and will return va of same dimensions.

### Examples

* Draw the variogram for v=r=1 :

```julia-repl
julia> d=collect(0:0.05:2); va=expoV(d,1,1); 
       using Plots; h=plot(d,va); display(h);
```

### Dates & authors

* Modified April 23, 2026 -- Created February 27, 2026
* Patrick Bogaert

""" 
function expoV(d,v,r)
    
    ### Do unit testing

    d=UT_modelCV("expoV",d,[],r,[])

    ### Compute values 

    va=v*(1 .- exp.(-3*d/r))

    return va
end
