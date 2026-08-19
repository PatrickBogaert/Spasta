# Prediction : localregression - predict using a Savitzky-Golay filter

""" 
    (zk,vk)=localregression(ck,c,z,dmax,nmax,s,deg;st=false,sc=missing,verb=false)

Local weighted least squares regression using a multivariate polynomial 
linear regression model. Weights are proportional to the values of the 
Gaussian pdf evaluated at the Euclidean distances/time increments between 
prediction locations and surrounding locations where values are at hand. 
Formally, this is equivalent to LOESS and Savitzky-Golay filtering.

### Arguments and returns

* ck : array (nk,ndim) -- coordinates of the prediction locations
* c : array (n,ndim) -- coordinates of the known values
* z : vector (n) -- known values at the c locations
* dmax : scalar -- maximum radius for the neighbourhood
* nmax : scalar -- maximum number of closest locations
* s : scalar -- length scale parameter defining the amount of smoothing
* deg : array (ndim,ndim) -- lower triangular matrix of integers 
* zk : vector (nk) -- predicted values at ck locations 
* vk : vector (nk) -- estimated variances for predicted values zk

See the `designmatrix()` function for the way deg should be defined.

The length scale parameter corresponds to the standard deviation
of the Gaussian pdf. Setting dmax=4*s is thus reasonable as weights 
are close to 0 beyond that distance.

For prediction locations with an empty neighbourhood or located too 
far away from the observed values for computing accurate weights,
predicted values and estimated variances are set to missing.

### Optional arguments

* st : boolean -- if true, first ndim-1 columns of ck and c are spatial coordinates 
       while last column are time instants (default value is false)
* sc : scalar -- scaling factor used when st=true, so that space-time distance is 
       now d=ds+sc*dt, with ds the spatial Euclidean distance, dt the time increment, 
       and d<=dmax to be fulfilled (default value is missing)
* verb : boolean -- verbose mode; if true, print the count of predicted values (default value is false)

### Examples

* Let us first define some initial arguments ck=[xk yk], c=[x y] and z in 2D :

```julia-repl
julia> ck=[0.5 0.5]; c=rand(5,2); z=randn(5);
```

* For using the regression model Z = b0 + b1\\*x + b2\\*y + e and all values, we have : 

```julia-repl
julia> deg=[1 0; 0 1]; nmax=dmax=Inf;
```

* For predicting now at ck with s=1, we have : 

```julia-repl
julia> s=1; (zk,vk)=localregression(ck,c,z,dmax,nmax,s,deg); display([zk vk]);
```

* Note that using a deg array filled only with 0's coresponds to the use of a
  single constant (i.e. a zero-degree polynomial) for the regression model. This 
  yields the same result as the `kernelsmoothing()` function :

```julia-repl
julia> deg=[0 0;0 0]; 
       (zk1,vk)=localregression(ck,c,z,dmax,nmax,s,deg);
       zk2=kernelsmoothing(ck,c,z,dmax,nmax,s); 
       display([zk1 zk2]);
```

### Dates & authors

* Modified August 10, 2026 -- Created February 19, 2026
* Patrick Bogaert

""" 
function localregression(ck,c,z,dmax,nmax,s,deg;st=false,sc=missing,verb=false)

    ### Do unit tests and get dimensions

    (c,z,_,_,_)=UT_czidx("localregression",c,z,[],st)
    (ck,c,nk,_,_)=UT_c1c2("localregression",ck,c,st)
    zk=Vector{Union{Float64,Missing}}(missing,nk)
    vk=Vector{Union{Float64,Missing}}(missing,nk)

    ### Loop over prediction locations

    for i in 1:nk

        if verb==true 
            printcount(i,nk;msg="localregression")
        end

        c0=ck[i,:]                      # extract coordinates of ith location
        c0=reshape(c0,1,:)              # make sure this is 1 by ndim array (ndim not specified)
        (idx,d)=neighbours(c0,c,dmax,nmax;st,sc)  # select neighbourhood
        if !isempty(idx)                # at least one location in neighbourhood

            cidx=c[idx,:]               # select corresponding coordinates
            if length(idx)==1           # if there is a single location in cidx
                cidx=reshape(cidx,1,:)      # make sure this is 1 by ndim array (ndim not specified)
            end

            zidx=z[idx]                 # select corresponding values
            X=designmatrix(cidx,deg)    # build design matrix for the regression model

            w=gausspdf.(d;m=0,v=s^2)    # calculate the weights from the Gaussian kernel
            w=w./sum(w);                # normalize the weights
            if !isnan(w[1])             # if normalized weights are NaN's resulting from 0/0
                (b,Vb,s2)=leastsquares(X,zidx;w)    # estimate the parameters of the model
                X0=designmatrix(c0,deg)             # build design matrix at prediction location c0
                X0=vec(X0)                          # convert X0 to a Vector
                zk[i]=X0'*b                         # compute the WLS prediction
                vk[i]=X0'*Vb*X0                     # compute the variance of prediction      
            end
        end
    end

    return zk,vk
end
