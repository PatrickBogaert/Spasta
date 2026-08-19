# Stats : leastsquares - ordinary/weighted least squares estimation of polynomials

""" 
    (b,Vb,s2)=leastsquares(X,z;w=missing)

Ordinary least squares (OLS) or weighted least squares (WLS) estimation 
for a multivariate polynomial linear regression model z=X*b+e, where X 
is a design matrix obtained from X=designmatrix(c,deg). See the `designmatrix` 
function for help about the definition of the regression model.

### Arguments and returns

* X : array (n,k) -- design matrix of the regression model
* z : vector (n) -- sample values 
* b : vector (k) -- estimated parameters for the model z=X*b+e
* Vb : array (k,k) -- covariance matrix for the parameters estimates
* s2 : scalar -- estimated variance of the regression residuals

### Optional parameters

* w : vector (n) -- weights associated to z (default value is missing)

OLS estimation is done when w is not specified, while WLS estimation is done 
when w is specified. Weights w should sum to one (renormalization is
automatically enforced on the fly).

### Examples

See the `designmatrix()` function for some examples of regression models 
and the way X is built from X=designmatrix(c,deg).

* For obtaining the OLS estimated value corresponding to c, use directly
  the output of the `designmatrix()` and `leastsquares()` functions : 
```julia-repl
julia> X=designmatrix(c,deg); (b,Vb,s2)=leastsquares(X,z); zest=X*b
```

* For obtaining the OLS estimated value corresponding to another line vector c0, 
  build a new design matrix X0 :
```julia-repl
julia> X=designmatrix(c,deg); (b,Vb,s2)=leastsquares(X,z); X0=designmatrix(c0,deg); zest0=X0*b
```

### Dates & authors

* Modified July 14, 2026 -- Created February 17, 2026
* Patrick Bogaert

""" 
function leastsquares(X,z;w=missing)

    z=Float64.(z)             # avoid z to be of Any type (needed for \ )
    (n,p)=size(X)             # get dimensions

    if ismissing(w)       #--- Case of OLS estimation
        XtX=X'*X
        condnum=cond(XtX)     # check condition number
        if condnum>1e15       
          @warn("leastsquares : X'*X matrix is close to singular.")
        end
        b=(XtX)\(X'*z)        # OLS estimates of the parameters
    else                  #--- Case of WLS estimation
        w=w/sum(w)            # make sure weights sum to one
        W=diagm(w)            # build diagonal matrix of weights
        XtWX=X'*W*X
        condnum=cond(XtWX)    # check condition number
        if condnum>1e15
          @warn("leastsquares : X'*W*X matrix is close to singular.")
        end
        b=(XtWX)\(X'*W*z)     # WLS estimates of the parameters
    end

    b=vec(b)                  # convert b to a Vector
    zest=X*b                  # estimated value of z at c
    res=z-zest                # estimated regression residuals
    s2=(res'*res)/(n-p);      # estimated variance of residuals

    if ismissing(w)          
        Vb=inv(XtX).*s2;      # estimated covariance matrix of OLS estimates
    else
        Vb=inv(XtWX).*s2;     # estimated covariance matrix of WLS estimates
    end

    return b,Vb,s2
end
