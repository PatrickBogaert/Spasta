# Models : nugV - nugget effect variogram model

""" 
    va=nugV(d,v)

Nugget effect variogram model. This model is valid in an Euclidean space of any dimension.

### Arguments and returns

* d : scalar/vector/array -- distances for which the variogram values are sought
* v : scalar -- variance of the model
* va : scalar/vector/array -- variogram values at distances d 

The function operates on scalar, vector and array of any dimensions for 
d and will return va of same dimensions.

### Examples

* Draw the variogram for v=1 :

```julia-repl
julia> d=collect(0:0.05:2); va=nugV(d,1); 
       using Plots; h=plot(d,va); display(h);
```

### Dates & authors

* Modified April 23, 2026 -- Created February 27, 2026
* Patrick Bogaert

""" 
function nugV(d,v)

    ### Do unit testing

    d=UT_modelCV("nugV",d,[],[],[])

    ### Compute values 

    va=v*(.!iszero.(d))

    return va
end