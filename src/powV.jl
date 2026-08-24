# Models : powV - power variogram model

""" 
    va=powV(d,v,r)

Power variogram model. This model is valid in an Euclidean space of any dimension. 
It does not correspond to a second-order stationary process and so it does not have 
a covariance model counterpart.

### Arguments and returns

* d : scalar/vector/array -- distances for which the variogram values are sought
* v : scalar -- slope of the model (with v>0)
* r : scalar -- power of the model (with 0<v<2)
* va : scalar/vector/array -- variogram values at distances d 

The function operates on scalar, vector and array of any dimensions for 
d and will return va of same dimensions.

### Examples

* Draw the variogram for v=r=1 :

```julia-repl
julia> d=collect(0:0.05:2); va=powV(d,1,1); 
       using Plots; h=plot(d,va); display(h);
```

### Dates & authors

* Modified April 23, 2026 -- Created February 27, 2026
* Patrick Bogaert

""" 
function powV(d,v,r)

    ### Do unit testing

    d=UT_modelCV("powV",d,[],[],[])

    if v<=0
        @warn("powV : slope must be positive.")
    end

    if r<=0 || r>=2
        @error("powV : power must be positive and lower than 2.")
    end

    ### Compute values 

    va=v*(d.^r)

    return va
end