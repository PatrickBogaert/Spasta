# Models : linV - linear variogram model

""" 
    va=linV(d,v)

Linear variogram model. This model is valid in an Euclidean space of any dimension. 
It does not correspond to a second-order stationary process and so it does not have 
a covariance model counterpart.

### Arguments and returns

* d : scalar/vector/array -- distances for which the variogram values are sought
* v : scalar -- slope of the model (with v>0)
* va : scalar/vector/array -- variogram values at distances d 

The function operates on scalar, vector and array of any dimensions for 
d and will return va of same dimensions.

Note that the linear variogram is a special case of the power variogram model. 
See the `powV()` function.

### Examples

* Draw the variogram for v=1 :

```julia-repl
julia> d=collect(0:0.05:2); va=linV(d,1); 
       using Plots; h=plot(d,va); display(h);
```

### Dates & authors

* Modified April 23, 2026 -- Created February 27, 2026
* Patrick Bogaert

""" 
function linV(d,v)

    ### Do unit testing

    d=UT_modelCV("linV",d,[],[],[])
    
    if v<=0
        @warn("linV : slope must be positive.")
    end

    ### Compute values 

    va=v*d

    return va
end