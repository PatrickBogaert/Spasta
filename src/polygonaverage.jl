# Prediction : polygonaverage - predict average over a polygonal block

"""
    (mp,vp)=polygonaverage(xp,yp,c,z,modname,modpar;idxp=missing,idx=missing,A=missing,nblock=100,algo="quasi")

Predict the average value over a polygonal block conditionally to observed 
values at neighbouring locations, where these values are assumed to be zero-mean 
distributed.

The polygon inner side is discretized at a set of random locations, so that
point-to-block covariances and block-to-block covariances are numerically
estimated by averaging the corresponding covariance matrices.

The predicted value and prediction variance correspond to the simple 
block (co)kriging predicted values and prediction variance. By construction,
the predicted average is Gaussian distributed if the conditioning
values are Gaussian distributed too.

### Arguments and returns

* xp : vector (np) -- coordinates of the polygon vertices along the x axis
* yp : vector (np) -- coordinates of the polygon vertices along the y axis
* c : array (n,ndim) -- coordinates at n locations where values are known  
* z : vector (n) -- known values at coordinates c
* modname : vector (k) -- strings with the name(s) of the covariogram model(s)
* modpar : vector (k) -- parameters of the corresponding model(s)
* mp : scalar -- predicted value of the polygonal block average
* vp : scalar -- variance of the predicted polygonal block average

See the `model()` function for details about the covariogram model names 
and parameters encoding in modname and modpar. This function requires that 
modname only contains covariogram models.

### Optional arguments

* idxp : scalar -- positive integer value for the variable to be predicted (default value is missing)
* idx : vector (n) -- positive integer values for variables known at c (default value is missing)
* A : vector (k) -- positive definite arrays (nv,nv) (default value is missing)
* nblock : scalar -- number of random locations used for the polygon discretization (default value is 100)
* algo : string -- algorithm used for the random locations (default value is "quasi")
  * algo="pseudo" : use classical pseudo-random numbers
  * algo="quasi" : use Sobol quasi-random numbers

The idxp scalar and idx vector can contain any mixture of positive integer values ranging 
from 1 to nv, where nv is the number of variables involved in the multivariate case.

See the `coregfit()` function for more details about the way A is encoding the dependence
between the nv variables in the multivariate case. The first parameter (i.e., the variance)
of (the possibly nested) (co)variogram model as specified in modpar is thus 
neglected, as the variance/covariance values are now encoded in A.

### Examples

* Let us first define arbitrary polygon, locations and values over the unit square:
```julia-repl
julia> xp=[0.1,0.9,0.7,0.9,0.1,0.5]; yp=[0.9,0.9,0.4,0.1,0.1,0.6];
       c=rand(20,2); modname="expoC"; modpar=[1,0.5]; 
       z=simuchol(c,modname,modpar); 
       h1=scatter(c[:,1],c[:,2];markercolor=:red,legend=:none); 
       h1=polygonplot(xp,yp,h1;colorin=:blue,alphain=0.1,legend=:none); 
       plot!(h1;xlims=(0,1),ylims=(0,1)); display(h1); 
```
* Let us now estimate the corresponding polygonal block average:
```julia-repl
julia> (mp,vp)=polygonaverage(xp,yp,c,z,modname,modpar);
       display([mp vp]);
```

### Dates & authors

* Modified December 03, 2026 -- Created December 02, 2026
* Patrick Bogaert

"""
function polygonaverage(xp,yp,c,z,modname,modpar;idxp=missing,idx=missing,A=missing,nblock=100,algo="quasi")

    ### Do unit tests

    (c,z,idx,n,ndim)=UT_czidx("polygonaverage",c,z,idx,[])
    (xp,yp,_)=UT_polygon("polygonaverage",xp,yp)
    (modname,modpar,A,_)=UT_modA("polygonaverage",modname,modpar,A)

    ### Build idxblock vector from idxp scalar if needed

    if !ismissing(idx) && !ismissing(idxp)
        idxblock=Int.(ones(nblock)*idxp)
    end

    ### Check for dimensions in space(-time)

    if ndim!=2
        error("polygonaverage : c must have two columns for 2D spatial coordinates.")
        return
    end

    ### Check for the use of covariogram model(s)

    cov0=coord2K([0 0],[0 0],modname,modpar)    # variance of the covariogram model(s) at null distance
    if iszero(cov0)
        @error("polygonaverage : a covariogram cannot be equal to 0 at null distance ; check if a variogram is not used instead.");
    end

    ### Define random locations inside the polygon

    cblock=randpolygon(nblock,xp,yp;algo)   

    ### Build various covariance scalar/matrix/vectors

    if !ismissing(idx) && !ismissing(idxp)
        idx_all=[idx;idxblock]
    else
        idx_all=missing
    end
    c_all=[c;cblock]
    K=coord2K(c_all,c_all,modname,modpar;idx1=idx_all,idx2=idx_all,A)

    Kaa=K[1:n,1:n]              # extract point-to-point covariance matrix

    Kab=K[1:n,n+1:end]          # extract point-to-block covariance matrix
    Kab=mean(Kab,dims=2)        # vector of mean point to block covariance
    Kab=vec(Kab)                # convert column matrix to vector

    Kbb=K[n+1:end,n+1:end]      # extract block-to-block covariance matrix
    Kbb=mean(vec(Kbb))          # mean block-to-block covariance (variance of the block)

    ### Do the prediction

    lam=Kaa\Kab                 # solve the kriging system
    mp=lam'*z                   # compute the block average
    invKaa=Kaa\I                # compute the inverse of Kaa
    vp=Kbb-Kab'*invKaa*Kab      # compute the prediction variance

    ### Return the results

    return mp,vp

end