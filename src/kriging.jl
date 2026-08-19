# Prediction : kriging - predict using a best linear unbiased predictor

""" 
    (zk,vk)=kriging(ck,c,z,modname,modpar,dmax,nmax;poly=0,idxk=missing,idx=missing,A=missing,filtmean=true,filtmod=missing,st=false,sc=missing,verb=false)

Kriging linear prediction at a set of locations using surrounding values 
in a neighbourhood. Weights are obtained by solving a linearly constrained 
system of linear equations.

### Arguments and returns

* ck : array (nk,ndim) -- coordinates of the prediction locations
* c : array (n,ndim) -- coordinates of the known values
* z : vector (n) -- known values at the c locations
* modname : vector (k) -- strings with the name(s) of the (co)variogram model(s)
* modpar : vector (k) -- parameters of the corresponding model(s)
* dmax : scalar -- maximum radius for the neighbourhood
* nmax : scalar -- maximum number of closest locations
* zk : vector (nk) -- predicted values at ck locations 
* vk : vector (nk) -- variances of predicted values 

For prediction locations with an empty neighbourhood, predicted 
values and variances are set to missing. 

See the `model()` function for details about the (co)variogram model names 
and parameters encoding in modname and modpar.

Note that this function covers a variety of distinct cases, these
including simple/ordinary/universal kriging, simple/ordinary cokriging 
and filtered kriging, as specified by the optional arguments if required.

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

Do note that sc is only used here for the selection of the space-time neighbourhood 
in combination with dmax and nmax, while spatial distances and time increments are
handled separately for computing space-time covariogram values.

The default value poly=0 corresponds to ordinary kriging, i.e. a constant mean 
in each prediction neighbourhood. For simple kriging (i.e. a mean equal to 0), set 
poly=NaN. In the univariate case, for universal kriging with a hyperplane or a full 
quadratic model with respect to the coordinates, set poly=1 or poly=2, respectively. 
In the multivariate case, values are restricted to poly=NaN or poly=0, and the same
value of poly his considered for all variables at the same time. Note that using 
variogram models instead of covariance models requires that poly is at least equal to 0.
Note too that the number of values in the prediction neighbourhood must at least be 
equal to the number of terms to be estimated for the linear model of the mean ; 
selecting poly=1 or 2 may thus require selecting large values for dmax and nmax.

In the multivariate case, the idxk vector specifies which variable is predicted at
each coordinate in ck, while the idx vector specifies which variable is known at each 
coordinate in c. Ihese indexes can contain any mixture of integer values ranging 
from 1 to nv, where nv is the number of variables involved in the multivariate case.

See the `coregfit()` function for more details about the way A is encoding the dependence
between the nv variables in the multivariate case. The first parameter (i.e., the variance)
of (the possibly nested) (co)variogram model as specified in modpar is thus neglected, 
as the variance/covariance values are now encoded in A.

When filtmod=missing, it is then assumed that filtmod=Int.(ones(k)), where k is
the length of modname, so that no part of the (co)variogram model is filtered out. 
Default values for filtmod and filtmean thus yield classical kriging. See [1] for 
the properties of filtered kriging. Prediction variances are only computed when using
covariogram model(s); missing values are returned when using variogram model(s).

### Examples

* Let us first define some initial arguments :

```julia-repl
julia> ck=collect(0:0.1:3); c=[0;1;2;3]; z=[0.75;1;0.6;1]; 
       modname=["nugC","expoC"]; modpar=[1,[1,1]]; dmax=Inf; nmax=Inf; 
```

* To predict using ordinary kriging (default choice) :

```julia-repl
julia> (zk,_)=kriging(ck,c,z,modname,modpar,dmax,nmax);
       using Plots; h0=scatter(c,z,label="z"); 
       plot!(h0,ck,zk,label="kriged"); display(h0); 
```

* To filter out the nugget effect :

```julia-repl
julia> (zkf,_)=kriging(ck,c,z,modname,modpar,dmax,nmax;filtmod=[0,1]);
       plot!(h0,ck,zkf,label="filtered"); display(h0); 
```

* Let us now define additional arguments for cokriging :

```julia-repl
julia> u=[1,1,2,2]; uk=Int.(ones(size(ck,1))); A=[[1 0;0 1],[1 0.9;0.9 1]]; 
```

* To compare kriging (using only 2 first values) with cokriging (using 4 values)

```julia-repl
julia>  (zk_krig,_)=kriging(ck,c[u.==1],z[u.==1],modname,modpar,dmax,nmax);
        (zk_cokrig,_)=kriging(ck,c,z,modname,modpar,dmax,nmax;idxk=uk,idx=u,A);
        h1=scatter(c,z,label="z"); plot!(h1,ck,zk_krig,label="kriged"); 
        plot!(h1,ck,zk_cokrig,label="cokriged"); display(h1)
```

### References

* [1] Cressie, N.A.C. Statistics for Spatial Data, revised edition, New York, John Wiley & Sons, 1993.

### Dates & authors

* Modified August 10, 2026 -- Created June 08, 2026
* Patrick Bogaert

""" 
function kriging(ck,c,z,modname,modpar,dmax,nmax;poly=0,idxk=missing,idx=missing,A=missing,filtmean=true,filtmod=missing,st=false,sc=missing,verb=false)

    ### Do unit tests and get dimensions

    (modname,modpar,A,nmod)=UT_modA("kriging",modname,modpar,A)
    (c,z,idx,_,_)=UT_czidx("kriging",c,z,idx,st)
    (ck,c,nk,_,ndim)=UT_c1c2("kriging",ck,c,st)
    zk=Vector{Union{Float64,Missing}}(missing,nk)
    vk=Vector{Union{Float64,Missing}}(missing,nk)

    ### Check for type of model based on covariance at null space(-time) distance

    cov0=coord2K([0 0],[0 0],modname,modpar;st)     # variance at null space(-time) distance (0 for variogram model)

    if iszero(cov0)
        isvariogram=true
    else
        isvariogram=false
    end

    if (st==true) && (isvariogram==true)
        @error("kriging : calculated variance is equal to 0 -- only space-time covariogram model(s) can be used.")
    end

    ### Check for polynomial degree

    if !isnan(poly)
        if ismissing(A) && poly ∉ (0,1,2) 
            @error("kriging : polynomial order must be NaN or must belong to {0,1,2} for univariate case.")
        end
        if !ismissing(A) && !isnan(poly) && !iszero(poly)
            @error("kriging : polynomial order must be NaN or 0 for multivariate case (cokriging).")
        end
    end

    ### Check for filtmod size

    if !ismissing(filtmod)
        if nmod!=length(filtmod)
            @error("kriging : filtmod must have the same length as modname and modpar.")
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
            printcount(i,nk;msg="kriging")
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

            zloc=z[loc]                 # select corresponding values
            cloc=c[loc,:]               # select corresponding locations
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
            if isvariogram              # case for variogram model
                vk[i]=-vk[i]            
            end

            ### set prediction variance to missing if variogram model with filtmean or filtmod

            if isvariogram && (filtmean==false || !ismissing(filtmod))
                vk[i]=missing
            end

        end
    end

    return zk,vk
end