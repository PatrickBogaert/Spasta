# Models : ratquaC - rational quadratic covariogram model

""" 
    co=ratquaC(d,v,r,k)

Rational quadratic covariogram model. This model is valid in an Euclidean 
space of any dimension.

### Arguments and returns

* d : scalar/vector/array -- distances for which the covariogram values are sought
* v : scalar -- variance of the model
* r : scalar -- range of the model
* k : scalar -- scaling of the model (with k>0)
* co : scalar/vector/array -- covariogram values at distances d 

The function operates on scalar, vector and array of any dimensions for 
d and will return co of same dimensions.

Note that choosing k=1 yields the Cauchy covariogram model, while choosing 
k-->Inf yields the Gaussian covariogram model. 

### Examples

* Draw the covariogram for v=r=k=1 :

```julia-repl
julia> d=collect(0:0.05:2); co=ratquaC(d,1,1,1); 
       using Plots; h=plot(d,co); display(h);
```

### Dates & authors

* Modified April 23, 2026 -- Created March 15, 2026
* Patrick Bogaert

""" 
function ratquaC(d,v,r,k)
    
    ### Do unit testing

    d=UT_modelCV("ratquaC",d,[],r,k)

    ### Compute values 

    co=v*( 1 .+ (((d/r).^2)/(2*k))).^(-k)

    return co
end
