# Models : nugC - nugget effect covariogram model

""" 
    co=nugC(d,v)

Nugget effect covariogram model. This model is valid in an Euclidean space of any dimension.

### Arguments and returns

* d : scalar/vector/array -- distances for which the covariogram values are sought
* v : scalar -- variance of the model
* co : scalar/vector/array -- covariogram values at distances d 

The function operates on scalar, vector and array of any dimensions for 
d and will return co of same dimensions.

### Examples

* Draw the covariogram for v=1 :

```julia-repl
julia> d=collect(0:0.05:2); co=nugC(d,1); 
       using Plots; h=plot(d,co); display(h);
```

### Dates & authors

* Modified April 23, 2026 -- Created February 27, 2026
* Patrick Bogaert

""" 
function nugC(d,v)

    ### Do unit testing

    d=UT_modelCV("nugC",d,[],[],[])

    ### Compute values 

    co=v*iszero.(d)

    return co
end