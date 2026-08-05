# Simulation : simuseqcond - simulate conditionally values using a sequential method

"""
    z=simuseqcond(c,ci,zi,modname,modpar,dmax,nmax;nsim=1,idx=missing,idxi=missing,A=missing,st=false,sc=missing,verb=false)

Conditional simulation of Gaussian-distributed correlated values at a set of 
coordinate using sequential simulations of univariate conditional distributions, 
combined with a shuffling of the locations where simulated values are sought.

This simulation method is especially recommended for simulating random vectors 
over a large set of coordinates, as it does not involve a large amount of memory 
requirement thanks to the sequential approach. For obvious efficiency reasons, 
the same shuffling is used for all simulations if several of them are required. 
See also the `simucholcond` function for an alternative simulation algorithm.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations where simulated values are sought
* ci : array (ni,ndim) -- coordinates at ni locations where values are known  
* zi : vector (ni) -- known values at coordinates ci
* modname : vector (k) -- strings with the name(s) of the covariogram model(s)
* modpar : vector (k) -- parameters of the corresponding model(s)
* dmax : scalar -- maximum distances to consider for the neighbourhood at each simulation step
* nmax : scalar -- maximum number of closest locations to consider at each simulation step
* z : vector (n) -- simulated values at coordinates c

See the `model` function for details about the covariogram model names 
and parameters encoding in modname and modpar. This function requires that 
modname only contains covariogram models.

As a rule of thumb, dmax should be chosen such that correlation between locations 
separated by a distance > dmax is reasonably negligible, while nmax can be used to 
limit the number of locations to the closest (i.e., the most relevant) ones. The 
values for nmax and dmax directly impact the speed of the algorithm.

### Optional arguments

* nsim : scalar -- required number of independently simulated vectors (default value is 1)
* idx : vector (n) -- positive integer values for variables to be simulated at c (default value is missing)
* idxi : vector (ni) -- positive integer values for variables known at ci (default value is missing)
* A : vector (k) --  positive definite arrays (nv,nv) that encode the (co)variances (default value is missing)
* st : boolean -- if true, first ndim-1 columns of c are spatial coordinates 
       while last column are time instants (default value is false)
* sc : scalar -- scaling factor used when st=true, so that space-time distance is 
       now d=ds+sc*dt, with ds the spatial Euclidean distance, dt the time increment, 
       and d<=dmax to be fulfilled (default value is missing)
* verb : boolean -- verbose mode ; if true, print the progression (default value is false)

Do note that sc is only used here for the selection of the space-time neighbourhood 
in combination with dmax and nmax, while spatial distances and time increments are
handled separately for computing space-time covariogram values.

If nsim is different from 1, then z is an array (n,nsim) where each column 
corresponds to one simulated random vector.

The idx vector specifies which variable is simulated at each coordinate in c, while 
the idxi vector specifies which variable is known at each coordinate in ci. Ihese
indexes can contain any mixture of integer values ranging from 1 to nv, where nv is 
the number of variables involved in the multivariate case.

See the `coregfit` function for more details about the way A is encoding the dependence
between the nv variables in the multivariate case. The first parameter (i.e., the variance)
of (the possibly nested) (co)variogram model as specified in modpar is thus 
neglected, as the variance/covariance values are now encoded in A.

### Examples

* See the `simucholcond` function for some examples ; this function only uses dmax and nmax
  as additional arguments.

### Dates & authors

* Modified July 15, 2026 -- Created March 16, 2026
* Patrick Bogaert

"""
function simuseqcond(c,ci,zi,modname,modpar,dmax,nmax;nsim=1,idx=missing,idxi=missing,A=missing,st=false,sc=missing,verb=false)

    ### Chek for issues with inputs

    (idx1,idx2)=duplicate(c)
    if !isempty(idx1)
        if ismissing(A)
            @error("simuseqcond : c cannot contain duplicate coordinates (numerical issues).")
            return
        else
            idxtemp1=idx[idx1]
            idxtemp2=idx[idx2]
            if iszero(min(abs.(idxtemp1-idxtemp2)...))
                @error("simuseqcond : c cannot contain duplicate coordinates and index (numerical issues).")
                return
            end
        end
    end

    (idx1,idx2)=duplicate(c,ci)
    if !isempty(idx1)
        if ismissing(A)
            @error("simuseqcond : c and ci cannot share identical coordinates (numerical issues).")
            return
        else
            idxtemp1=idx[idx1]
            idxtemp2=idxi[idx2]      
            if iszero(min(abs.(idxtemp1-idxtemp2)...))
                @error("simuseqcond : c and ci cannot share identical coordinates and index (numerical issues).")
                return
            end 
        end 
    end

    ### Do unit tests and get dimensions

    (c,_,idx,n,_)=UT_czidx("simuseqcond",c,[],idx,st)
    (ci,zi,idxi,ni,_)=UT_czidx("simuseqcond",ci,zi,idxi,st)
    (modname,modpar,A,_)=UT_modA("simuseqcond",modname,modpar,A)

    z=Array{Float64}(undef,ni+n,nsim)

    ### Check for the use of covariogram model(s)

    cov0=coord2K([0 0],[0 0],modname,modpar;st)   # variance of the covariogram model(s) at null distance
    if iszero(cov0)
        @error("simuseqcond : a covariogram cannot be equal to 0 at null distance ; check if a variogram is not used instead.");
    end

    ### Randomly shuffled locations and index

    r=sample(1:n,n,replace=false)       # build randomly shuffled index vector
    c=c[r,:]                            # randomly shuffled locations
    if !ismissing(A)
        idx=idx[r]                      # randomly shuffled index if needed
    end

    ### Account the conditioning locations, values and index as the first ni ones

    c=[ci;c]                    # augmented array of locations
    if !ismissing(A)
        idx=[idxi;idx]          # augmented index if needed
    end

    zi=kron(zi,ones(1,nsim))    # same values for all simulations
    z[1:ni,:]=zi                # augmented array of values

    ### Loop over locations after the first ni ones

    for i in ni:ni+n-1

        c0=c[i+1,:]                                     # set ith+1 shuffled location as target c0
        c0=reshape(c0,1,:)                              # make sure this is 1 by ndim array (ndim not specified)
        (inn,d)=neighbours(c0,c[1:i,:],dmax,nmax;st,sc) # identify neighbourhood of c0

        ### Build marginal variance K00

        if ismissing(A)                                 # if univariate case
            K00=coord2K(c0,c0,modname,modpar;st)            # marginal variance at c0
        else                                            # if multivariate case
            idx0=idx[i+1]
            K00=coord2K(c0,c0,modname,modpar;idx1=idx0,idx2=idx0,A,st)
        end
        K00=K00[1]                                      # convert one-element matrix to scalar

        ### Build vector K0i and covariance matrix Kii

        if !isempty(inn)                                # if at least one location in neighbourhood

            ci=c[inn,:]
            if length(inn)==1                           # if there is a single location in ci
                ci=reshape(ci,1,:)                          # make sure this is 1 by ndim array (ndim not specified)
            end

            if ismissing(A)                         # if univariate case
                Kii=coord2K(ci,ci,modname,modpar;st)
                K0i=coord2K(c0,ci,modname,modpar;st)
            else                                    # if multivariate case
                idxi=idx[inn]
                Kii=coord2K(ci,ci,modname,modpar;idx1=idxi,idx2=idxi,A,st)
                K0i=coord2K(c0,ci,modname,modpar;idx1=idx0,idx2=idxi,A,st)
            end

            K0i_invKii=K0i*inv(Kii)           # intermediate result for speed improvement
            m0_if_i=K0i_invKii*z[inn,:]       # conditional expectations (m0 and mi's are null)
            v0_if_i=K00 .- K0i_invKii*K0i'    # conditional variance
            v0_if_i=first(v0_if_i)            # extract v0ifi as a scalar

            z[i+1,:]=randn(1,nsim)*sqrt(v0_if_i)+m0_if_i   # random draws from conditional Gaussian

        else
            z[i+1,:]=randn(1,nsim)*sqrt(K00)  # random draws from marginal Gaussian
        end

        ### Display progression if requested

        if verb==true
            printstyled("simuseqcond - location $(i-ni+1)/$n \n";color = :blue)
        end

    end

    z=z[ni+1:end,:]     # remove the first ni conditionning values
    z[r,:]=z            # shuffle back simulated values at right locations

    ### Reconvert z to Vector if nsim=1

    if nsim==1
        z=vec(z)
    end

    return z
end
