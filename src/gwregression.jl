# Prediction : gwregression - predict using geographically weighted regression

""" 
    (zk,vk)=gwregression(ck,c,Yk,Y,z,dmax,nmax,s,deg;st=false,sc=missing,verb=false)

Geographically weighted least squares regression using a multivariate 
polynomial linear regression model. Weights are proportional to the 
values of the Gaussian pdf evaluated at the Euclidean distances/time increments
between prediction locations and surrounding locations where values of the 
explanatory and response variables are at hand.

### Arguments and returns

* ck : array (nk,ndim) -- coordinates of the prediction locations
* c : array (n,ndim) -- coordinates of the known values
* Yk : array (nk,k) -- values for k explanatory variables at ck locations
* Y : array (n,k) -- values for k explanatory variables at c locations
* z : vector (n) -- known values for the response variable at the c locations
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

For prediction locations with an empty neighbourhood or too far 
away from the observed values for computing accurate weights,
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

* Let us consider the regression model Z = b0 + b1\\*y1 + b2\\*y2 + e with two 
  vectors y1 and y2 :

```julia-repl
julia> y1=rand(5); y2=rand(5); Y=[y1 y2]; 
       y1k=rand(1); y2k=rand(1); Yk=[y1k y2k];
       deg=[1 0; 0 1];
```

* For predicting now at ck with s=1 and all values, we have : 

```julia-repl
julia> s=1; nmax=dmax=Inf; 
       (zk,vk)=gwregression(ck,c,Yk,Y,z,dmax,nmax,s,deg); 
       display([zk vk]);
```

* Note that when coordinates are used as explanatory variables, this 
  yields the same result as the `localregression()` function. E.g. :

```julia-repl
julia> Yk=ck; Y=c; 
       (zk1,vk1)=gwregression(ck,c,Yk,Y,z,dmax,nmax,s,deg);
       (zk2,vk2)=localregression(ck,c,z,dmax,nmax,s,deg)
       display([zk1 zk2 vk1 vk2]);
```

### Dates & authors

* Modified August 10, 2026 -- Created February 20, 2026
* Patrick Bogaert

""" 
function gwregression(ck,c,Yk,Y,z,dmax,nmax,s,deg;st=false,sc=missing,verb=false)

    ### Do unit tests and get dimensions

    (c,z,_,_,_)=UT_czidx("gwregression",c,z,[],st)
    (ck,c,nk,_,_)=UT_c1c2("gwregression",ck,c,st)
    zk=Vector{Union{Float64,Missing}}(missing,nk)
    vk=Vector{Union{Float64,Missing}}(missing,nk)

    ### Loop over prediction locations

    for i in 1:nk

        if verb==true 
            printcount(i,nk;msg="gwregression")
        end
        
        c0=ck[i,:]                      # extract coordinates of ith location
        c0=reshape(c0,1,:)              # make sure this is 1 by ndim array (ndim not specified)
        (idx,d)=neighbours(c0,c,dmax,nmax;st,sc)  # select neighbourhood

        if !isempty(idx)                # at least one location in neighbourhood

            Yidx=Y[idx,:]               # select corresponding values for Y
            if length(idx)==1           # if there is a single line in Yidx
                Yidx=reshape(Yidx,1,:)      # make sure this is 1 by ndim array (ndim not specified)
            end

            zidx=z[idx]                 # select corresponding values for z
            X=designmatrix(Yidx,deg)    # build design matrix for the regression model
            w=gausspdf.(d;m=0,v=s^2)    # calculate the weights from the Gaussian kernel
            w=w./sum(w);                # normalize the weights
            if !isnan(w[1])             # if normalized weights are NaN's resulting from 0/0
                (b,Vb,s2)=leastsquares(X,zidx;w)    # estimate the parameters of the model
                Yk0=Yk[i,:]                         # extract explanatory variables at ith location
                Yk0=reshape(Yk0,1,:)                # make sure this is a 1 by k array
                X0=designmatrix(Yk0,deg)            # build design matrix at prediction location c0
                X0=vec(X0)                          # convert X0 to a Vector
                zk[i]=X0'*b                         # compute the WLS prediction
                vk[i]=X0'*Vb*X0                     # compute the variance of prediction           
            end
        end
    end

    return zk,vk
end
