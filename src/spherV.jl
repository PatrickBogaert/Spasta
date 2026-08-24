# Models : spherV - spherical variogram model

""" 
    va=spherV(d,v,r)

Spherical variogram model. This model is valid in an Euclidean space of dimension <=3.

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
julia> d=collect(0:0.05:2); va=spherV(d,1,1); 
       using Plots; h=plot(d,va); display(h);
```

### Dates & authors

* Modified April 23, 2026 -- Created February 27, 2026
* Patrick Bogaert

""" 
function spherV(d,v,r)
    
    ### Do unit testing

    d=UT_modelCV("spherV",d,[],r,[])

    ### Compute values 

    va=v*((3/2)*(d/r) .- (1/2)*(d/r).^3)
    idx=(d.>r)
    va[idx].=v

    return va
end
