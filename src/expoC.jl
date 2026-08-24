# Models : expoC - exponential covariogram model

""" 
    co=expoC(d,v,r)

Exponential covariogram model. This model is valid in an Euclidean space of any dimension.

### Arguments and returns

* d : scalar/vector/array -- distances for which the covariogram values are sought
* v : scalar -- variance of the model
* r : scalar -- range of the model
* co : scalar/vector/array -- covariogram values at distances d 

The function operates on scalar, vector and array of any dimensions for 
d and will return co of same dimensions.

### Examples

* Draw the covariogram for v=r=1 :

```julia-repl
julia> d=collect(0:0.05:2); co=expoC(d,1,1); 
       using Plots; h=plot(d,co); display(h);
```

### Dates & authors

* Modified April 23, 2026 -- Created February 27, 2026
* Patrick Bogaert

""" 
function expoC(d,v,r)

    ### Do unit testing

    d=UT_modelCV("expoC",d,[],r,[])

    ### Compute values 

    co=v*exp.(-3*d/r)

    return co
end
