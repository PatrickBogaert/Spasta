# Prediction : krigingME - predict using kriging with measurement errors

""" 
    (zk,vk)=krigingME(ck,c,z,v,modname,modpar,dmax,nmax;poly=0,idxk=missing,idx=missing,A=missing,filtmean=true,filtmod=missing,st=false,sc=missing,verb=false)

Kriging prediction by accounting for measurement errors (ME). This 
function requires that modname only contains covariogram models.

### Arguments and returns

* ck : array (nk,ndim) -- coordinates of the prediction locations
* c : array (n,ndim) -- coordinates of the known values
* z : vector (n) -- known values at the c locations
* v : vector (n) -- variances of the measurement errors at the c locations
* modname : vector (k) -- strings with the name(s) of the covariogram model(s)
* modpar : vector (k) -- parameters of the corresponding model(s)
* dmax : scalar -- maximum radius for the neighbourhood
* nmax : scalar -- maximum number of closest locations
* zk : vector (nk) -- predicted values at ck locations 
* vk : vector (nk) -- variances of predicted values 

Except for the additional v argument, this function uses the same arguments
and returns as the `kriging()` function. Do refer to `kriging()` for some 
additional information about them.

As a special case, when v is a null vector, the `krigingME()` and `kriging()` 
functions yield exactly the same result. However, this does not hold true when 
v[i] is different from 0, as it then acts as a regularization at corresponding
location c[i,:]. The effect of v should not be mistaken with the classical 
nugget effet. See [1,2] for more details.

### Optional arguments
     
* poly : scalar -- degree of the spatial polynomial for modeling the mean (default value is 0)
* idxk : vector (nk) -- positive integer values for variables predicted at ck (default value is missing)
* idx : vector (n) -- positive integer values for variables known at c (default value is missing)
* A : vector (k) --  positive definite arrays (nv,nv) that encode the (co)variances (default value is missing)
* filtmean : bolean -- if false, the mean is filtered out from the prediction (default value is true)
* filtmod : vector (k) -- boolean values such that filtmod[i]=false filters out the ith element 
                          of modname (default value is missing)
* st : boolean -- if true, first ndim-1 columns of ck and c are spatial coordinates 
       while last column are time instants (default value is false)
* sc : scalar -- scaling factor used when st=true, so that space-time distance is 
       now d=ds+sc*dt, with ds the spatial Euclidean distance, dt the time increment, 
       and d<=dmax to be fulfilled (default value is missing)
* verb : boolean -- verbose mode; if true, print the count of predicted values (default value is false)

This function uses the same optional arguments as the `kriging()` function. Do refer 
to `kriging()` for some additional information about them.

### Examples

* Let us first define some initial arguments:
```julia-repl
julia> ck=collect(0:0.1:3); c=[0;1;2;3]; 
       z=[0.75;1;0.6;1]; v=[0.3,1.0,0.5,0.1]; 
       modname="expoC"; modpar=[1,1]; dmax=Inf; nmax=Inf;
```

* To compare kriging without and with measurement errors:
```julia-repl
julia> (zk_krig,_)=kriging(ck,c,z,modname,modpar,dmax,nmax);
       (zk_ME,_)=krigingME(ck,c,z,v,modname,modpar,dmax,nmax);
       using Plots; h=scatter(c,z,label="z");
       plot!(h,ck,zk_krig,label="kriged"); 
       plot!(h,ck,zk_ME,label="with errors"); 
       display(h); 
```

* For examples related to the use of space-time models, do refer to the documentation 
  (in Markdown format) for a detailed discussion about the way such models are encoded 
  in the modname and modpar arguments.

#### References

* [1] Cressie, N.A.C. Statistics for Spatial Data, revised edition, New York, John Wiley & Sons, 1993.
* [2] Christensen, W.F. Filtered kriging for spatial data with heterogeneous measurement error variances, 
  Biometrics, Vol. 67, No. 3, pp. 947-957, 2001.

### Dates & authors

* Modified August 10, 2026 -- Created June 08, 2026
* Patrick Bogaert

""" 
function krigingME(ck,c,z,v,modname,modpar,dmax,nmax;poly=0,idxk=missing,idx=missing,A=missing,filtmean=true,filtmod=missing,st=false,sc=missing,verb=false)

    ### Do unit tests and get dimensions

    (modname,modpar,A,nmod)=UT_modA("krigingME",modname,modpar,A)
    (c,z,idx,_,_)=UT_czidx("krigingME",c,z,idx,st)
    (ck,c,nk,n,ndim)=UT_c1c2("krigingME",ck,c,st)
    zk=Vector{Union{Float64,Missing}}(missing,nk)
    vk=Vector{Union{Float64,Missing}}(missing,nk)

    ### Check for type of model based on covariance at null space(-time) distance

    cov0=coord2K([0 0],[0 0],modname,modpar;st)     # variance at null space(-time) distance (0 for variogram model)
    if iszero(cov0)
        @error("krigingME : calculated variance is equal to 0 -- only covariogram model(s) can be used.")
    end

    ### Check for variance of measurement errors

    if length(v)!=n
        @error("krigingME : array c and vector v must have identical first dimension.");
    end

    if min(v...)<0
        @error("krigingME : vector of variances v cannot contain negative values.");
    end

    ### Check for polynomial degree

    if !isnan(poly)
        if ismissing(A) && poly ∉ (0,1,2) 
            @error("krigingME : polynomial order must be NaN or must belong to {0,1,2} for univariate case.")
        end
        if !ismissing(A) && !isnan(poly) && !iszero(poly)
            @error("krigingME : polynomial order must be NaN or 0 for multivariate case (cokriging).")
        end
    end

    ### Check for filtmod size

    if !ismissing(filtmod)
        if nmod!=length(filtmod)
            @error("krigingME : filtmod must have the same length as modname and modpar.")
        end
    end

    ### Filter the model for right-hand side if required (including multivariate case)

    if ismissing(filtmod)
        modname_r=modname
        modpar_r=modpar
    else
        modname_r=[]
        modpar_r=[]
        for i in 1:nmod
            if filtmod[i]==1
                push!(modname_r,modname[i])
                push!(modpar_r,modpar[i])
            end
        end
    end

    if !ismissing(A)
        if ismissing(filtmod)
            A_r=A
        else
            A_r=[]
            for i in 1:nmod
                if filtmod[i]==1
                    push!(A_r,A[i])
                end
            end
        end
    end

    ### Loop over prediction locations

    for i in 1:nk

        if verb==true 
            printcount(i,nk;msg="krigingME")
        end

        c0=ck[i,:]          # extract coordinates of ith prediction location
        c0=reshape(c0,1,:)  # make sure this is 1 by ndim array (ndim not specified)
        (loc,_)=neighbours(c0,c,dmax,nmax;st,sc)

        ### Check if available information in local neighbourhood

        localinfo=false
        nloc=length(loc)
        if nloc>0               # if at least one value in neighbourhood
            if ismissing(A)         # univariate case
                localinfo=true      
            else                    # multivariate case
                idxloc=idx[loc]
                if idxk[i] ∈ unique(idxloc) # at least one value for same variable
                    localinfo=true 
                end
            end
        end
        
        ### Do the computation

        if localinfo==true  # if available information in local neighbourhood

            zloc=z[loc]         # select corresponding values
            cloc=c[loc,:]       # select corresponding locations
            if nloc==1                  # if there is a single location in cloc
                cloc=reshape(cloc,1,:)      # make sure this is 1 by ndim array (ndim not specified)
            end

            ### Build (co)variogram matrix K (left-hand side) and vector k (right-hand side)

            if ismissing(A)
                K=coord2K(cloc,cloc,modname,modpar;st)     # left-hand side (co)variogram matrix
                k=coord2K(cloc,c0,modname_r,modpar_r;st)   # right-hand side (co)variogram vector
                k0=coord2K(c0,c0,modname_r,modpar_r;st)    # variance at null distance
            else                                                       
                K=coord2K(cloc,cloc,modname,modpar;idx1=idxloc,idx2=idxloc,A,st)           # left-hand side (co)variogram matrix
                k=coord2K(cloc,c0,modname_r,modpar_r;idx1=idxloc,idx2=idxk[i],A=A_r,st)    # right-hand side (co)variogram vector
                k0=coord2K(c0,c0,modname_r,modpar_r;idx1=idxk[i],idx2=idxk[i],A=A_r,st)    # variance at null distance
            end

            ### Augment K with measurement error variances if required

            if !ismissing(v)
                vloc=v[loc]
                K=K+diagm(vloc)
            end

            ### various cases for poly (X : left-hand side matrix ; x : right-hand side vector)

            if ismissing(A)         # univariate case
                if isnan(poly)          # for poly=NaN
                    X=zeros(nloc,0)
                    x=zeros(1,0)
                elseif poly==0          # for poly=0
                    X=ones(nloc,1)
                    x=ones(1,1)
                elseif poly==1          # for poly=1
                    deg=Int.(diagm(ones(ndim)))
                    X=designmatrix(cloc,deg)
                    x=designmatrix(c0,deg)
                elseif poly==2          # for poly=2
                    deg=Int.(LowerTriangular(ones(ndim,ndim)))+Int.(diagm(ones(ndim)))
                    X=designmatrix(cloc,deg)
                    x=designmatrix(c0,deg)
                end
            else                    # multivariate case
                if isnan(poly)          # for poly=NaN
                    X=zeros(nloc,0)         # null matrix with appropriate dimension
                    x=zeros(1,0)            # null vector with appropriate dimension
                elseif poly==0          # for poly=0 (sum of weights =0 except for predicted variable)
                    idxuni=unique(idxloc)   # list of existing variables
                    nv=length(idxuni)       # number of distinct variables
                    X=zeros(nloc,nv)        
                    for j in 1:nv
                        X[:,j]=(idxloc.==idxuni[j]) # assign 1's to appropriate lines
                    end
                    x=zeros(1,nv)
                    x[idxk[i].==idxuni].=1   # assign 1 to appropriate element
                end
            end

            ### Augment the system with the constraints (possibly by filtering the mean)

            ncolX=size(X,2)
            O=zeros(ncolX,ncolX)
            Kconstr=[[K X];[X' O]]
            if filtmean==true
                kconstr=[k;x']      # account for the mean at prediction location
            else
                kconstr=[k;0*x']    # discard the mean at prediction location
            end

            ### Solve the system and compute predicted values/prediction variances

            w=Kconstr\kconstr           # solve for the linear system of equations
            w=w[1:nloc]                 # keep only the kriging weights
            wt=w'                       # store vector of transposed weights
            zk[i]=wt*zloc               # compute predicted value
            vk[i]=(k0 .-2*wt*k .+ wt*K*w)[1]  # compute prediction variance

        end
    end

    return zk,vk
end