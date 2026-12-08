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

* Let us define the design matrix of a simple model at 5 locations in 2D:
```julia-repl
julia> c=rand(5,2); deg=[1 0 ; 0 1]; 
       X=designmatrix(c,deg);       # model is E[Z] = b0 + b1*x + b2*y
       display(X);
```

* Let us now build fictitious observed values:
```julia-repl
julia> Ez= 2 .+ 1*c[:,1] + 3*c[:,2]; # model is E[Z] = 2 + 1*x + 3*y
       e=randn(5)/10;                # random errors
       z=Ez+e;                       # observed values
```

* The estimated parameters and values are then obtained with:
```julia-repl
julia> (b,Vb,s2)=leastsquares(X,z); display(b);
        zest=X*b; display([z zest]);
```

* The estimated value at c0=[0 0] is then obtained with:
```julia-repl
julia> c0=[0 0]; X0=designmatrix(c0,deg); 
       zest0=X0*b; display(zest0);
```

### Dates & authors

* Modified November 24, 2026 -- Created February 17, 2026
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
        invXtX=XtX\I      
        Vb=invXtX*s2;      # estimated covariance matrix of OLS estimates
    else
        invXtWX=XtWX\I
        Vb=invXtWX*s2;     # estimated covariance matrix of WLS estimates
    end

    return b,Vb,s2
end
